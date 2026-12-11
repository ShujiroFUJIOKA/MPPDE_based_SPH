! PETScによる圧力Poisson方程式の求解
! =======================================================================
! 非対称PPEのPETSc永続ソルバー．
! 初回：Mat/Vec/KSPを生成し，固定COO疎構造を登録して前処理を構築する．
! 以後：MatShell係数，右辺，初期解を更新し，前処理再構築時のみP_aijを更新する．
! MPI拡張時はshell_neighbor_gidを所有・ゴースト自由度の局所番号に対応付ける．
! 既定オプション：
! -ppe_use_shell_operator true
! -ppe_pc_rebuild_interval 0
! -ppe_pc_rebuild_iter_threshold 30
! -ksp_type bcgs
! -ksp_pc_side right
! -ppe_gamg_shift_rel 1.0e-3
! -ppe_verify_true_residual true（全Neumannの場合のみ）
! -ppe_timing_interval 100
! MatShellは単一MPIランクに対応する．複数ランクでは明示AIJを選択する．
! PetscFinalizeの前にfinalize_poisson_particleを呼び出す．
! 圧力自由度：NPRES_DIRICHLET=0（既知値），NPRES_ACTIVE=1（未知値），
! NPRES_NEUMANN=2（既知法線微分の寄与を右辺に組み込み済み）．
! Dirichlet自由度が存在すれば圧力基準がある．全Neumannでは圧力を固定せず，
! (Q*A*Q + sigma*(I-Q))*p = Q*b を求解する．Qは有効自由度の平均を除去する射影．
! sigmaは有効対角成分の絶対値の最大値．GAMGの前処理行列のみ符号とシフトを調整する．
! P_aij(active) = s*A(active) + delta*I，delta = shift_rel*sigma > 0．
! 境界の単位行列ブロックは変更しない．他の前処理ではシフトしない．
! GAMGには全行のスカラー定数近零空間モードを与える．全Neumann射影は単一ランク専用．
! =======================================================================

module particle_ppe_reuse_state
#include <petsc/finclude/petscksp.h>
  use petscksp
  use omp_lib
  implicit none

  integer, parameter, public :: NPRES_DIRICHLET = 0
  integer, parameter, public :: NPRES_ACTIVE    = 1
  integer, parameter, public :: NPRES_NEUMANN   = 2

  ! ----------------------------- PETScオブジェクト -------------------------
  Mat, save :: P_aij
  Mat, save :: A_shell
  Vec, save :: x_ppe, rhs_ppe, true_residual_ppe
  KSP, save :: ksp_ppe
  PC,  save :: pc_ppe
  logical, allocatable, save :: pressure_active_mask(:)
  real(8), save :: gauge_scale_ppe = 1.0d0
  PetscReal, save :: gamg_shift_rel_ppe = 1.0d-3
  real(8), save :: gamg_shift_ppe = 0.0d0, gamg_sign_ppe = 1.0d0
  logical, save :: gamg_selected_ppe = .false.
  logical, save :: gamg_near_space_set_ppe = .false.
  PetscBool, save :: verify_true_residual_ppe = PETSC_TRUE
  PetscBool, save :: error_on_failure_ppe = PETSC_FALSE

  ! 圧力状態の変化検出用の最小有効グローバル番号．圧力固定には使用しない．
  integer, save :: gauge_gid_ppe = -1

  ! ----------------------------- 状態フラグ ---------------------------
  logical, save :: ppe_initialized = .false.
  PetscBool, save :: use_shell = PETSC_TRUE
  logical, save :: gauge_enabled_ppe = .false.
  logical, save :: gauge_evaluated_ppe = .false.
  real(8), save :: gauge_constant_residual_ppe = 0.0d0
  integer, save :: pressure_anchor_count_ppe = 0
  integer, save :: neumann_wall_count_ppe = 0
  integer, save :: dirichlet_wall_count_ppe = 0
  integer, save :: active_pressure_count_ppe = 0

  ! ----------------------------- 配列寸法 ----------------------------
  integer, save :: nnp_saved = 0
  integer, save :: nnp_ref_saved = 0
  integer, save :: nband_saved = 0
  integer, save :: n_global_saved = 0

  PetscMPIInt, save :: rank_saved = 0
  PetscMPIInt, save :: nproc_saved = 1
  PetscInt, save :: n_local_saved = 0
  PetscInt, save :: n_global_petsc_saved = 0
  PetscInt, save :: istart_saved = 0
  PetscInt, save :: iend_saved = 0
  PetscInt, save :: ncoo_saved = 0
  integer, save :: ncoo_local_saved = 0

  ! ----------------------------- 固定疎構造 -------------------------
  integer, allocatable, save :: pattern_numt(:)
  integer, allocatable, save :: pattern_npart(:,:)
  PetscInt, allocatable, save :: coo_rows(:)
  PetscInt, allocatable, save :: coo_cols(:)

  ! ----------------------------- 係数・作業配列 ---------------------------
  PetscScalar, allocatable, save :: coo_values(:)
  PetscScalar, allocatable, save :: rhs_work(:)
  PetscScalar, allocatable, save :: x_work(:)

  integer, allocatable, save :: shell_numt(:)

  ! shell_neighbor_gidは近傍のグローバル自由度，shell_local_colは単一ランクの局所番号．MPI拡張時は所有・ゴースト番号へ対応付ける．
  integer, allocatable, save :: shell_neighbor_gid(:,:)
  integer, allocatable, save :: shell_local_col(:,:)

  PetscScalar, allocatable, save :: shell_diag(:)
  PetscScalar, allocatable, save :: shell_coeff(:,:)

  ! ----------------------------- 前処理再構築条件 ------------------------
  ! 0は定期再構築なし．反復悪化，圧力基準の変更，求解失敗時に再構築する．
  integer, save :: pc_rebuild_interval = 0
  integer, save :: pc_iteration_threshold = 30
  integer, save :: timing_print_interval = 100
  integer, save :: last_pc_build_nst = 0
  integer, save :: previous_iterations = 0
  logical, save :: force_rebuild_next = .true.

  ! ----------------------------- 時間計測 --------------------------------
  real(8), save :: shell_matmult_time = 0.0d0
  integer, save :: shell_matmult_calls = 0
  real(8), save :: init_other_time = 0.0d0
  real(8), save :: init_prealloc_time = 0.0d0

  integer, save :: solve_count = 0
  integer, save :: pc_build_count = 0
  real(8), save :: cumulative_total_time = 0.0d0
  real(8), save :: cumulative_setup_time = 0.0d0
  real(8), save :: cumulative_solve_time = 0.0d0

contains

  subroutine initialize_particle_ppe(nnp, nnp_ref, nband, &
                                      n_global_particle, numt, npart, gid)
    implicit none

    integer, intent(in) :: nnp, nnp_ref, nband, n_global_particle
    integer, intent(in) :: numt(nnp)
    integer, intent(in) :: npart(nband,nnp)
    integer, intent(in) :: gid(nnp_ref)

    PetscErrorCode :: ierr
    PetscBool      :: option_found
    PetscInt       :: option_value
    PetscReal      :: default_rtol
    character(len=80) :: pc_type_name
    integer        :: mpierr
    integer        :: i, j, k, idx, base, local_col
    integer        :: invalid_i, invalid_j, invalid_k
    integer(8)     :: ncoo_8
    real(8)        :: t0, t_prealloc

    t0 = omp_get_wtime()
    init_other_time = 0.0d0
    init_prealloc_time = 0.0d0

    if (ppe_initialized) call destroy_particle_ppe_state(.false.)

    ! ランク番号を取得
    call MPI_Comm_rank(PETSC_COMM_WORLD, rank_saved, mpierr) 
    if (mpierr /= 0) error stop 'MPI_Comm_rank failed'

    ! MPIプロセス数を取得
    call MPI_Comm_size(PETSC_COMM_WORLD, nproc_saved, mpierr)
    if (mpierr /= 0) error stop 'MPI_Comm_size failed'

    ! 入力サイズチェック
    call validate_dimensions(nnp, nnp_ref, nband, n_global_particle)

    ! 1ノードと複数ノード用の切り替え
    use_shell = PETSC_TRUE  ! 既定値は有効（単一MPIランク用）
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                              '-ppe_use_shell_operator', use_shell, &
                              option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetBool(-ppe_use_shell_operator)')

    ! 前処理の再構成頻度 1 (ステップ数基準)
    option_value = int(0,kind=kind(option_value))
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                            '-ppe_pc_rebuild_interval', option_value, &
                            option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetInt(-ppe_pc_rebuild_interval)')
    pc_rebuild_interval = max(0,int(option_value))

    ! 前処理の再構成頻度 2 (反復数基準)
    option_value = int(30,kind=kind(option_value))  ! 既定値：30回を超える場合に再構築
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                            '-ppe_pc_rebuild_iter_threshold', option_value, &
                            option_found, ierr)
    call check_petsc(ierr, &
                      'PetscOptionsGetInt(-ppe_pc_rebuild_iter_threshold)')
    pc_iteration_threshold = max(0,int(option_value))

    ! 計算時間の表示頻度
    option_value = int(100,kind=kind(option_value))  ! 既定値：100ステップごと
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                            '-ppe_timing_interval', option_value, &
                            option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetInt(-ppe_timing_interval)')
    timing_print_interval = max(0,int(option_value))

    ! GAMG前処理行列専用の相対シフト．
    gamg_shift_rel_ppe = 1.0d-3
    call PetscOptionsGetReal(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                             '-ppe_gamg_shift_rel', gamg_shift_rel_ppe, option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetReal(-ppe_gamg_shift_rel)')
    if (.not. (gamg_shift_rel_ppe >= 0.0d0 .and. gamg_shift_rel_ppe <= 1.0d0)) then
      error stop 'PPE: -ppe_gamg_shift_rel must be between 0 and 1.'
    end if

    verify_true_residual_ppe = PETSC_TRUE
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                             '-ppe_verify_true_residual', verify_true_residual_ppe, option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetBool(-ppe_verify_true_residual)')

    ! 再試行できるようKSPを正常復帰させ，利用者の設定を保存する．
    error_on_failure_ppe = PETSC_FALSE
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
                             '-ksp_error_if_not_converged', error_on_failure_ppe, option_found, ierr)
    call check_petsc(ierr, 'PetscOptionsGetBool(-ksp_error_if_not_converged)')

    if (use_shell .and. nproc_saved /= 1) then
      if (rank_saved == 0) then
        write(*,'(A)') 'The OpenMP particle MatShell supports one MPI rank.'
        write(*,'(A)') 'Use -ppe_use_shell_operator false for MPI execution.'
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if

    nnp_saved      = nnp
    nnp_ref_saved  = nnp_ref
    nband_saved    = nband
    n_global_saved = n_global_particle

    n_local_saved        = int(nnp,kind=kind(n_local_saved))
    n_global_petsc_saved = int(n_global_particle, &
                                kind=kind(n_global_petsc_saved))

    ncoo_8 = int(nnp,kind=8)*int(nband+1,kind=8)
    if (ncoo_8 > int(huge(ncoo_local_saved),kind=8)) then
      if (rank_saved == 0) then
        write(*,'(A,I0)') 'COO entry count exceeds integer range: ', ncoo_8
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if

    ncoo_local_saved = int(ncoo_8)
    ncoo_saved = int(ncoo_local_saved,kind=kind(ncoo_saved))

    allocate(pattern_numt(nnp))
    allocate(pattern_npart(nband,nnp))
    allocate(coo_rows(ncoo_local_saved))
    allocate(coo_cols(ncoo_local_saved))
    allocate(coo_values(ncoo_local_saved))
    allocate(rhs_work(nnp))
    allocate(x_work(nnp))
    allocate(shell_numt(nnp))
    allocate(shell_neighbor_gid(nband,nnp))
    allocate(shell_local_col(nband,nnp))
    allocate(shell_diag(nnp))
    allocate(shell_coeff(nband,nnp))
    ! 配列の初期化
!$omp parallel default(none) &
!$omp shared(ncoo_local_saved,nnp,nband,coo_rows,coo_cols,coo_values, &
!$omp        pattern_npart,shell_neighbor_gid,shell_local_col, &
!$omp        shell_coeff,shell_diag,shell_numt) &
!$omp private(idx,i,j)

!$omp do
    do idx = 1, ncoo_local_saved
      coo_rows(idx)   = int(-1,kind=kind(coo_rows(idx)))
      coo_cols(idx)   = int(-1,kind=kind(coo_cols(idx)))
      coo_values(idx) = 0.0d0
    end do
!$omp end do nowait

!$omp do
    do i = 1, nnp
      shell_diag(i) = 0.0d0
      shell_numt(i) = 0

      do j = 1, nband
        pattern_npart(j,i)      = 0
        shell_neighbor_gid(j,i)  = -1
        shell_local_col(j,i)     = 1
        shell_coeff(j,i)         = 0.0d0
      end do
    end do
!$omp end do
!$omp end parallel

    ! 前処理用の疎行列 P_aij を作成
    call MatCreate(PETSC_COMM_WORLD, P_aij, ierr)
    call check_petsc(ierr, 'MatCreate(P_aij)')

    call MatSetSizes(P_aij, n_local_saved, n_local_saved, &
                     n_global_petsc_saved, n_global_petsc_saved, ierr)
    call check_petsc(ierr, 'MatSetSizes(P_aij)')

    call MatSetType(P_aij, MATAIJ, ierr)
    call check_petsc(ierr, 'MatSetType(P_aij,MATAIJ)')

    call MatSetFromOptions(P_aij, ierr)
    call check_petsc(ierr, 'MatSetFromOptions(P_aij)')

    call MatGetOwnershipRange(P_aij, istart_saved, iend_saved, ierr)
    call check_petsc(ierr, 'MatGetOwnershipRange(P_aij)')

    if (iend_saved-istart_saved /= n_local_saved) then
      if (rank_saved == 0) then
        write(*,'(A,I0,A,I0)') 'PETSc local rows=', &
          int(iend_saved-istart_saved), ', particle rows=', nnp
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if

    do i = 1, nnp
      if (gid(i) /= int(istart_saved)+i-1) then
        write(*,'(A,I0,A,I0,A,I0)') 'Invalid owned gid on rank ', &
          int(rank_saved), ': particle=', i, ', gid=', gid(i)
        call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
      end if
    end do

    ! 圧力自由度の状態に依存しない疎構造を登録する．境界成分は後でゼロにする．
    invalid_i = 0
    invalid_j = 0
    invalid_k = 0

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp,nnp_ref,nband,n_global_particle,numt,npart,gid, &
!$omp        istart_saved,coo_rows,coo_cols,pattern_numt, &
!$omp        pattern_npart,shell_neighbor_gid,shell_local_col,use_shell) &
!$omp private(i,j,k,idx,base,local_col) &
!$omp reduction(max:invalid_i,invalid_j,invalid_k)
    do i = 1, nnp
      base = (i-1)*(nband+1)

      if (numt(i) < 0 .or. numt(i) > nband) then
        invalid_i = max(invalid_i,i)
        cycle
      end if

      pattern_numt(i) = numt(i)

      idx = base + 1
      coo_rows(idx) = int(gid(i),kind=kind(coo_rows(idx)))
      coo_cols(idx) = int(gid(i),kind=kind(coo_cols(idx)))

      do j = 1, numt(i)
        k = npart(j,i)
        if (k < 1 .or. k > nnp_ref) then
          invalid_i = max(invalid_i,i)
          invalid_j = max(invalid_j,j)
          invalid_k = max(invalid_k,k)
          cycle
        end if

        if (gid(k) < 0 .or. gid(k) >= n_global_particle) then
          invalid_i = max(invalid_i,i)
          invalid_j = max(invalid_j,j)
          invalid_k = max(invalid_k,gid(k))
          cycle
        end if

        pattern_npart(j,i) = k
        shell_neighbor_gid(j,i) = gid(k)
        idx = base + 1 + j
        coo_rows(idx) = int(gid(i),kind=kind(coo_rows(idx)))
        coo_cols(idx) = int(gid(k),kind=kind(coo_cols(idx)))

        local_col = gid(k)-int(istart_saved)+1
        if (use_shell) then
          if (local_col < 1 .or. local_col > nnp) then
            invalid_i = max(invalid_i,i)
            invalid_j = max(invalid_j,j)
            invalid_k = max(invalid_k,gid(k))
          else
            shell_local_col(j,i) = local_col
          end if
        end if
      end do
    end do
!$omp end parallel do

    if (invalid_i /= 0) then
      write(*,'(A,I0,A,I0,A,I0)') 'Invalid initial PPE topology: i=', &
        invalid_i, ', slot=', invalid_j, ', index/gid=', invalid_k
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if

    ! 前処理用のCOO形式の疎行列 P_aij の非ゼロ位置をPETScに登録
    t_prealloc = omp_get_wtime()
    call MatSetPreallocationCOO(P_aij, ncoo_saved, &
                                coo_rows, coo_cols, ierr)
    call check_petsc(ierr, 'MatSetPreallocationCOO(P_aij)')
    init_prealloc_time = omp_get_wtime()-t_prealloc

    ! 行列積用のMatShell作成
    if (use_shell) then
      call MatCreateShell(PETSC_COMM_WORLD, n_local_saved, n_local_saved, &
                          n_global_petsc_saved, n_global_petsc_saved, &
                          PETSC_NULL_INTEGER, A_shell, ierr)
      call check_petsc(ierr, 'MatCreateShell(A_shell)')

      call register_shell_operations(ierr)
      call check_petsc(ierr, 'register_shell_operations')
    end if

    ! ===== 解ベクトル・線形ソルバー・前処理作成部分 ================
    ! P_aijと同サイズの解ベクトル(x_ppe)と右辺(rhs_ppe)作成
    call MatCreateVecs(P_aij, x_ppe, rhs_ppe, ierr)
    call check_petsc(ierr, 'MatCreateVecs(P_aij)')
    call VecDuplicate(rhs_ppe, true_residual_ppe, ierr)
    call check_petsc(ierr, 'VecDuplicate(true_residual_ppe)')

    ! 反復法ソルバー作成
    call KSPCreate(PETSC_COMM_WORLD, ksp_ppe, ierr)
    call check_petsc(ierr, 'KSPCreate')

    if (use_shell) then
    ! MatShell使用時 -> 行列積：Ax，前処理構築：P_aij
      call KSPSetOperators(ksp_ppe, A_shell, P_aij, ierr)
      call check_petsc(ierr, 'KSPSetOperators(A_shell,P_aij)')
    else
    ! MatShell非使用時 -> 行列積・前処理構築：P_aij
      call KSPSetOperators(ksp_ppe, P_aij, P_aij, ierr)
      call check_petsc(ierr, 'KSPSetOperators(P_aij,P_aij)')
    end if

    ! 非対称PPEの既定反復法はBiCGSTAB．実行時オプションで変更可能．
    call KSPSetType(ksp_ppe, KSPBCGS, ierr)
    call check_petsc(ierr, 'KSPSetType(KSPBCGS)')

    ! 右前処理では既定のBCGS残差ノルムは非前処理残差となる．実行時に変更可能．
    call KSPSetPCSide(ksp_ppe, PC_RIGHT, ierr)
    call check_petsc(ierr, 'KSPSetPCSide(PC_RIGHT)')

    call KSPGetPC(ksp_ppe, pc_ppe, ierr)
    call check_petsc(ierr, 'KSPGetPC')

    call PCSetType(pc_ppe, PCJACOBI, ierr)
    call check_petsc(ierr, 'PCSetType(PCJACOBI)')

    ! 相対残差の収束条件を既定で10^(-10)に設定
    default_rtol = 1.0d-10
    call KSPSetTolerances(ksp_ppe, default_rtol, PETSC_DEFAULT_REAL, &
                          PETSC_DEFAULT_REAL, PETSC_DEFAULT_INTEGER, ierr)
    call check_petsc(ierr, 'KSPSetTolerances')

    ! 前ステップの解を初期値として利用
    call KSPSetInitialGuessNonzero(ksp_ppe, PETSC_TRUE, ierr)
    call check_petsc(ierr, 'KSPSetInitialGuessNonzero')

    call KSPSetFromOptions(ksp_ppe, ierr)
    call check_petsc(ierr, 'KSPSetFromOptions')

    ! 実行時オプション適用後に実際の前処理種別を取得する．
    call PCGetType(pc_ppe, pc_type_name, ierr)
    call check_petsc(ierr, 'PCGetType')
    gamg_selected_ppe = (trim(pc_type_name) == 'gamg')
    gamg_near_space_set_ppe = .false.
    if (use_shell .and. gamg_selected_ppe) then
      ! 最細レベルの残差を含むMG階層全体で疎行列Pmatを使用する．
      call PCSetUseAmat(pc_ppe, PETSC_FALSE, ierr)
      call check_petsc(ierr, 'PCSetUseAmat(FALSE)')
    end if

    ! 収束理由を確認し，前処理を再構築して一度再試行するため，KSPの異常終了を無効化する．実行時設定の読み込み後に設定する．
    call KSPSetErrorIfNotConverged(ksp_ppe, PETSC_FALSE, ierr)
    call check_petsc(ierr, 'KSPSetErrorIfNotConverged(FALSE)')

    last_pc_build_nst = 0
    previous_iterations = 0
    force_rebuild_next = .true.
    solve_count = 0
    pc_build_count = 0
    cumulative_total_time = 0.0d0
    cumulative_setup_time = 0.0d0
    cumulative_solve_time = 0.0d0
    shell_matmult_time = 0.0d0
    shell_matmult_calls = 0

    ppe_initialized = .true.

    init_other_time = omp_get_wtime()-t0-init_prealloc_time

    call print_omp_and_reuse_info()
  end subroutine initialize_particle_ppe

  subroutine register_shell_operations(ierr_out)
    implicit none

    PetscErrorCode, intent(out) :: ierr_out
    external particle_ppe_matmult_reuse
    external particle_ppe_get_diagonal_reuse

    ierr_out = 0

    ! MatShellの行列積と対角取得の指定
    call MatShellSetOperation(A_shell, MATOP_MULT, &
                              particle_ppe_matmult_reuse, ierr_out)
    if (ierr_out /= 0) return
    call MatShellSetOperation(A_shell, MATOP_GET_DIAGONAL, &
                              particle_ppe_get_diagonal_reuse, ierr_out)
  end subroutine register_shell_operations

  subroutine validate_fixed_topology(nnp, nnp_ref, nband, numt, npart, gid)
    implicit none

    integer, intent(in) :: nnp, nnp_ref, nband
    integer, intent(in) :: numt(nnp)
    integer, intent(in) :: npart(nband,nnp)
    integer, intent(in) :: gid(nnp_ref)

    integer :: i, j, k
    integer :: changed_i, changed_j, changed_value
    integer :: mpierr

    changed_i = 0
    changed_j = 0
    changed_value = 0

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp,nnp_ref,numt,npart,gid,pattern_numt,pattern_npart, &
!$omp        n_global_saved) &
!$omp private(i,j,k) &
!$omp reduction(max:changed_i,changed_j,changed_value)
    do i = 1, nnp
      if (numt(i) /= pattern_numt(i)) then
        changed_i = max(changed_i,i)
        changed_value = max(changed_value,abs(numt(i)-pattern_numt(i)))
        cycle
      end if

      do j = 1, pattern_numt(i)
        k = npart(j,i)
        if (k < 1 .or. k > nnp_ref) then
          changed_i = max(changed_i,i)
          changed_j = max(changed_j,j)
          changed_value = max(changed_value,abs(k))
        else if (k /= pattern_npart(j,i)) then
          changed_i = max(changed_i,i)
          changed_j = max(changed_j,j)
          changed_value = max(changed_value,abs(k-pattern_npart(j,i)))
        else if (gid(k) < 0 .or. gid(k) >= n_global_saved) then
          changed_i = max(changed_i,i)
          changed_j = max(changed_j,j)
          changed_value = max(changed_value,abs(gid(k)))
        end if
      end do
    end do
!$omp end parallel do

    if (changed_i /= 0) then
      if (rank_saved == 0) then
        write(*,'(A,I0,A,I0)') 'PPE topology changed after nst=1: i=', &
          changed_i, ', slot=', changed_j
        write(*,'(A)') 'The persistent COO pattern is no longer valid.'
        write(*,'(A)') 'Rebuild the PETSc PPE state when neighbours change.'
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if
  end subroutine validate_fixed_topology

! 各ステップでのPPEの係数・右辺・初期解を更新
  ! 射影演算子用の有効圧力マスクを更新する．零空間ベクトルは有効行で1，境界行で0．
  subroutine configure_pressure_projection(npres, changed)
    implicit none
    integer, intent(in) :: npres(nnp_ref_saved)
    logical, intent(inout) :: changed

    if (gauge_enabled_ppe .and. .not. use_shell) then
      error stop 'Full-Neumann projected PPE requires MatShell (one MPI rank).'
    end if
    if (.not. allocated(pressure_active_mask)) then
      allocate(pressure_active_mask(nnp_saved))
      changed = .true.
    else
      if (any(pressure_active_mask .neqv. (npres(1:nnp_saved) == NPRES_ACTIVE))) changed = .true.
    end if
    pressure_active_mask = (npres(1:nnp_saved) == NPRES_ACTIVE)
  end subroutine configure_pressure_projection

  subroutine update_operator_and_rhs(b, solution, hij, npres)
    implicit none

    real(8), intent(in)    :: b(nnp_saved)
    real(8), intent(inout) :: solution(nnp_ref_saved)
    real(8), intent(in)    :: hij(nband_saved+1,nnp_saved)
    integer, intent(in)    :: npres(nnp_ref_saved)

    integer :: i, j, k, idx, base
    PetscScalar :: coefficient_local, diagonal_local, rhs_i

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_saved,nband_saved,b,solution,hij,npres, &
!$omp        pattern_numt,pattern_npart,coo_values,rhs_work,x_work, &
!$omp        shell_numt,shell_diag,shell_coeff) &
!$omp private(i,j,k,idx,base,coefficient_local,diagonal_local,rhs_i)
    do i = 1, nnp_saved
      base = (i-1)*(nband_saved+1)
      x_work(i) = real(solution(i),kind=kind(x_work(i)))
      do j = 0, nband_saved
        coo_values(base+1+j) = 0.0d0
      end do
      do j = 1, nband_saved
        shell_coeff(j,i) = 0.0d0
      end do

      if (npres(i) == NPRES_ACTIVE) then
        diagonal_local = real(hij(pattern_numt(i)+1,i),kind=kind(diagonal_local))
        rhs_i = real(b(i),kind=kind(rhs_i))
        coo_values(base+1) = diagonal_local
        shell_diag(i) = diagonal_local
        shell_numt(i) = pattern_numt(i)

        do j = 1, pattern_numt(i)
          k = pattern_npart(j,i)
          coefficient_local = real(hij(j,i),kind=kind(coefficient_local))
          idx = base + 1 + j
          select case (npres(k))
          case (NPRES_ACTIVE)
            coo_values(idx) = coefficient_local
            shell_coeff(j,i) = coefficient_local
          case (NPRES_NEUMANN)
            coo_values(idx) = 0.0d0
            shell_coeff(j,i) = 0.0d0
          case (NPRES_DIRICHLET)
            coo_values(idx) = 0.0d0
            shell_coeff(j,i) = 0.0d0
            rhs_i = rhs_i - coefficient_local*real(solution(k),kind=kind(rhs_i))
          case default
            coo_values(idx) = 0.0d0
            shell_coeff(j,i) = 0.0d0
          end select
        end do
      else
        coo_values(base+1) = 1.0d0
        shell_diag(i) = 1.0d0
        shell_numt(i) = 0
        rhs_i = real(solution(i),kind=kind(rhs_i))
      end if
      rhs_work(i) = rhs_i
    end do
!$omp end parallel do
    if (gauge_enabled_ppe) then
      gauge_scale_ppe = maxval(abs(shell_diag), mask=pressure_active_mask)
      if (gauge_scale_ppe <= tiny(1.0d0)) error stop 'Zero active PPE diagonal scale'
    end if
  end subroutine update_operator_and_rhs

  ! 疎前処理行列に最新係数を登録する．MatShellと右辺はシフトしない．通常再構築と再試行で同じ処理を使う．
  subroutine upload_ppe_preconditioning_matrix()
    implicit none
    PetscErrorCode :: ierr
    PetscInt :: nzero
    MatNullSpace :: near_space
    Vec :: unused_basis(1)
    integer :: i, j, base, dominant

    gamg_shift_ppe = 0.0d0
    gamg_sign_ppe = 1.0d0
    if (use_shell .and. gauge_enabled_ppe .and. gamg_selected_ppe) then
      ! 最大有効対角成分から符号を決める．負のLaplacianは前処理のみ符号反転し，境界の単位行列は保持する．
      dominant = maxloc(abs(shell_diag), dim=1, mask=pressure_active_mask)
      gamg_sign_ppe = sign(1.0d0, real(shell_diag(dominant),kind=8))
      gamg_shift_ppe = real(gamg_shift_rel_ppe,kind=8)*gauge_scale_ppe

      ! 有効ブロックに符号と対角シフトを適用する．元の係数から再設定するためシフトは累積しない．
!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_saved,nband_saved,pressure_active_mask,coo_values,shell_diag,shell_coeff, &
!$omp        gamg_sign_ppe,gamg_shift_ppe) private(i,j,base)
      do i = 1, nnp_saved
        if (.not. pressure_active_mask(i)) cycle
        base = (i-1)*(nband_saved+1)
        coo_values(base+1) = gamg_sign_ppe*shell_diag(i) + gamg_shift_ppe
        do j = 1, nband_saved
          coo_values(base+1+j) = gamg_sign_ppe*shell_coeff(j,i)
        end do
      end do
!$omp end parallel do

      if (.not. gamg_near_space_set_ppe) then
        ! GAMG用のスカラー定数近零空間モードを設定する．境界行でも非ゼロとし，孤立行で補間基底がゼロになることを避ける．nzero=0の配列はFortran API用のダミー．
        nzero = 0
        unused_basis(1) = x_ppe
        call MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_TRUE, nzero, unused_basis, near_space, ierr)
        call check_petsc(ierr, 'MatNullSpaceCreate(GAMG near space)')
        call MatSetNearNullSpace(P_aij, near_space, ierr)
        call check_petsc(ierr, 'MatSetNearNullSpace(P_aij)')
        call MatNullSpaceDestroy(near_space, ierr)
        call check_petsc(ierr, 'MatNullSpaceDestroy(GAMG near space)')
        gamg_near_space_set_ppe = .true.
      end if

      if (rank_saved == 0) then
        write(*,'(A,ES14.6)') 'PPE GAMG PC diagonal shift = ', gamg_shift_ppe
        write(*,'(A,F5.1)') 'PPE GAMG PC active block sign = ', gamg_sign_ppe
        if (gamg_shift_rel_ppe == 0.0d0) write(*,'(A)') 'WARNING: GAMG PC shift disabled.'
      end if
    end if

    call MatSetValuesCOO(P_aij, coo_values, INSERT_VALUES, ierr)
    call check_petsc(ierr, 'MatSetValuesCOO(P_aij)')
  end subroutine upload_ppe_preconditioning_matrix

! 作業配列をPETScベクトルへコピー
  subroutine load_petsc_vectors()
    implicit none

    PetscErrorCode :: ierr
    PetscScalar, pointer :: rhs_array(:)
    PetscScalar, pointer :: x_array(:)
    integer :: i
    PetscScalar :: rhs_mean, x_mean
    PetscScalar :: scalar_zero
    PetscReal :: rhs_norm

    call VecGetArrayF90(rhs_ppe, rhs_array, ierr)
    call check_petsc(ierr, 'VecGetArrayF90(rhs)')

    call VecGetArrayF90(x_ppe, x_array, ierr)
    call check_petsc(ierr, 'VecGetArrayF90(x)')

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_saved,rhs_array,x_array,rhs_work,x_work) private(i)
    do i = 1, nnp_saved
      rhs_array(i) = rhs_work(i)
      x_array(i) = x_work(i)
    end do
!$omp end parallel do

    if (gauge_enabled_ppe) then
      rhs_mean = sum(rhs_array, mask=pressure_active_mask)/dble(active_pressure_count_ppe)
      x_mean = sum(x_array, mask=pressure_active_mask)/dble(active_pressure_count_ppe)
      where (pressure_active_mask)
        rhs_array = rhs_array - rhs_mean
        x_array = x_array - x_mean
      elsewhere
        ! 非有効行は独立な単位行列行なので補助解をゼロにし，残差ノルムへの影響を避ける．実際の境界圧力は上書きしない．
        rhs_array = 0.0d0
        x_array = 0.0d0
      end where
    end if

    call VecRestoreArrayF90(rhs_ppe, rhs_array, ierr)
    call check_petsc(ierr, 'VecRestoreArrayF90(rhs)')

    call VecRestoreArrayF90(x_ppe, x_array, ierr)
    call check_petsc(ierr, 'VecRestoreArrayF90(x)')
    if (gauge_enabled_ppe) then
      call VecNorm(rhs_ppe, NORM_2, rhs_norm, ierr)
      call check_petsc(ierr, 'VecNorm(projected RHS)')
      if (rhs_norm == 0.0d0) then
        ! 同次PPEの平均ゼロ解はゼロベクトルである．
        scalar_zero = 0.0d0
        call VecSet(x_ppe, scalar_zero, ierr)
        call check_petsc(ierr, 'VecSet(zero RHS initial guess)')
      end if
    end if
  end subroutine load_petsc_vectors

  ! KSPSolve後に実際の射影系の残差を検証する．収束理由だけでは不十分な場合がある．
  subroutine verify_ppe_solution(reason, accepted, true_norm, true_limit, rhs_norm)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    KSPConvergedReason, intent(in) :: reason
    logical, intent(out) :: accepted
    PetscReal, intent(out) :: true_norm, true_limit, rhs_norm
    PetscErrorCode :: ierr
    PetscReal :: rtol, atol, dtol
    PetscInt :: maxits
    PetscScalar :: minus_one

    accepted = (reason > 0)
    true_norm = -1.0d0
    true_limit = -1.0d0
    rhs_norm = -1.0d0
    if (.not. gauge_enabled_ppe .or. .not. verify_true_residual_ppe) return

    ! 全Neumannの場合はKSPと同じ射影演算子を使用する．
    call MatMult(A_shell, x_ppe, true_residual_ppe, ierr)
    call check_petsc(ierr, 'MatMult(true PPE residual)')
    minus_one = -1.0d0
    call VecAYPX(true_residual_ppe, minus_one, rhs_ppe, ierr)
    call check_petsc(ierr, 'VecAYPX(true PPE residual)')
    call VecNorm(true_residual_ppe, NORM_2, true_norm, ierr)
    call check_petsc(ierr, 'VecNorm(true PPE residual)')
    call VecNorm(rhs_ppe, NORM_2, rhs_norm, ierr)
    call check_petsc(ierr, 'VecNorm(true PPE RHS)')
    call KSPGetTolerances(ksp_ppe, rtol, atol, dtol, maxits, ierr)
    call check_petsc(ierr, 'KSPGetTolerances(true PPE residual)')
    true_limit = max(atol,rtol*rhs_norm)
    ! 再帰残差の丸め誤差による誤判定を避けるため5%の余裕を設ける．
    accepted = accepted .and. ieee_is_finite(true_norm) .and. ieee_is_finite(rhs_norm) &
               .and. (true_norm <= 1.05d0*true_limit)
    if (reason > 0 .and. .not. accepted .and. rank_saved == 0) then
      write(*,'(A,ES14.6,A,ES14.6)') 'PPE KSP convergence rejected: true residual=', &
        true_norm, ', target=', true_limit
    end if
  end subroutine verify_ppe_solution

  subroutine update_pressure_gauge(npres, gid, hij, changed)
    implicit none
    integer, intent(in) :: npres(nnp_ref_saved)
    integer, intent(in) :: gid(nnp_ref_saved)
    real(8), intent(in) :: hij(nband_saved+1,nnp_saved)
    logical, intent(out) :: changed
    integer :: i, j, k, mpierr
    integer :: local_min_gid, global_min_gid
    integer :: local_active_count, global_active_count
    integer :: local_anchor_count, global_anchor_count
    integer :: local_neumann_count, global_neumann_count
    integer :: local_invalid_count, global_invalid_count
    integer :: old_gauge_gid, old_anchor_count
    real(8) :: row_sum, row_norm, row_ratio
    real(8) :: local_constant_residual, global_constant_residual
    logical :: old_gauge_enabled, new_gauge_enabled

    local_min_gid = huge(1)
    local_active_count = 0
    local_anchor_count = 0
    local_neumann_count = 0
    local_invalid_count = 0
    local_constant_residual = 0.0d0

    do i = 1, nnp_saved
      select case (npres(i))
      case (NPRES_DIRICHLET)
        local_anchor_count = local_anchor_count + 1
      case (NPRES_NEUMANN)
        local_neumann_count = local_neumann_count + 1
      case (NPRES_ACTIVE)
        local_active_count = local_active_count + 1
        local_min_gid = min(local_min_gid,gid(i))
        row_sum = hij(pattern_numt(i)+1,i)
        row_norm = abs(hij(pattern_numt(i)+1,i))
        do j = 1, pattern_numt(i)
          k = pattern_npart(j,i)
          if (npres(k) == NPRES_ACTIVE) then
            row_sum = row_sum + hij(j,i)
            row_norm = row_norm + abs(hij(j,i))
          end if
        end do
        if (row_norm > tiny(1.0d0)) then
          row_ratio = abs(row_sum)/row_norm
        else
          row_ratio = 0.0d0
        end if
        local_constant_residual = max(local_constant_residual,row_ratio)
      case default
        local_invalid_count = local_invalid_count + 1
      end select
    end do

    call MPI_Allreduce(local_active_count, global_active_count, 1, MPI_INTEGER, MPI_SUM, PETSC_COMM_WORLD, mpierr)
    if (mpierr /= 0) error stop 'MPI_Allreduce failed: active pressure count'
    call MPI_Allreduce(local_anchor_count, global_anchor_count, 1, MPI_INTEGER, MPI_SUM, PETSC_COMM_WORLD, mpierr)
    if (mpierr /= 0) error stop 'MPI_Allreduce failed: pressure anchors'
    call MPI_Allreduce(local_neumann_count, global_neumann_count, 1, MPI_INTEGER, MPI_SUM, PETSC_COMM_WORLD, mpierr)
    if (mpierr /= 0) error stop 'MPI_Allreduce failed: Neumann count'
    call MPI_Allreduce(local_invalid_count, global_invalid_count, 1, MPI_INTEGER, MPI_SUM, PETSC_COMM_WORLD, mpierr)
    if (mpierr /= 0) error stop 'MPI_Allreduce failed: invalid npres count'
    call MPI_Allreduce(local_constant_residual, global_constant_residual, 1, &
                       MPI_DOUBLE_PRECISION, MPI_MAX, PETSC_COMM_WORLD, mpierr)
    if (mpierr /= 0) error stop 'MPI_Allreduce failed: constant residual'

    if (global_invalid_count > 0) then
      if (rank_saved == 0) write(*,'(A,I0)') 'Invalid npres states detected: ', global_invalid_count
      call MPI_Abort(PETSC_COMM_WORLD,1,mpierr)
    end if
    if (global_active_count == 0) then
      if (rank_saved == 0) write(*,'(A)') 'PPE has no active pressure DOF.'
      call MPI_Abort(PETSC_COMM_WORLD,1,mpierr)
    end if

    new_gauge_enabled = (global_anchor_count == 0)
    old_gauge_enabled = gauge_enabled_ppe
    old_gauge_gid = gauge_gid_ppe
    old_anchor_count = pressure_anchor_count_ppe
    if (new_gauge_enabled) then
      call MPI_Allreduce(local_min_gid, global_min_gid, 1, MPI_INTEGER, MPI_MIN, PETSC_COMM_WORLD, mpierr)
      if (mpierr /= 0) error stop 'MPI_Allreduce failed for PPE gauge gid'
      gauge_gid_ppe = global_min_gid
    else
      gauge_gid_ppe = -1
    end if

    gauge_enabled_ppe = new_gauge_enabled
    gauge_constant_residual_ppe = global_constant_residual
    pressure_anchor_count_ppe = global_anchor_count
    neumann_wall_count_ppe = global_neumann_count
    dirichlet_wall_count_ppe = global_anchor_count
    active_pressure_count_ppe = global_active_count
    gauge_evaluated_ppe = .true.
    changed = (old_gauge_enabled .neqv. gauge_enabled_ppe)
    if (gauge_enabled_ppe .and. old_gauge_enabled) then
      if (old_gauge_gid /= gauge_gid_ppe) changed = .true.
    end if
    if (old_anchor_count /= pressure_anchor_count_ppe) changed = .true.
  end subroutine update_pressure_gauge

! 前処理を再構築するかの判定
  logical function should_rebuild_pc(nst, gauge_changed)
    implicit none

    integer, intent(in) :: nst
    logical, intent(in) :: gauge_changed

    should_rebuild_pc = .false.

    if (nst == 1) should_rebuild_pc = .true.
    if (force_rebuild_next) should_rebuild_pc = .true.
    if (gauge_changed) should_rebuild_pc = .true.

    if (pc_rebuild_interval > 0 .and. last_pc_build_nst > 0) then
      if (nst-last_pc_build_nst >= pc_rebuild_interval) &
        should_rebuild_pc = .true.
    end if

    if (pc_iteration_threshold > 0 .and. previous_iterations > 0) then
      if (previous_iterations > pc_iteration_threshold) &
        should_rebuild_pc = .true.
    end if
  end function should_rebuild_pc

  subroutine reset_shell_timing()
    implicit none

    shell_matmult_time = 0.0d0
    shell_matmult_calls = 0
  end subroutine reset_shell_timing

! 解析修了時の解法処理
  subroutine destroy_particle_ppe_state(print_summary)
    implicit none

    logical, intent(in) :: print_summary
    PetscErrorCode :: ierr

    if (.not. ppe_initialized) return

    if (print_summary .and. rank_saved == 0 .and. solve_count > 0) then
      write(*,'(A)') '--------------- PETSc PPE reuse summary --------------'
      write(*,'(A,T31,A,I0)') 'solves', ': ', solve_count
      write(*,'(A,T31,A,I0)') 'PC constructions', ': ', pc_build_count
      write(*,'(A,T31,A,F12.6,A)') 'average total', ': ', &
        cumulative_total_time/dble(solve_count), ' s'
      write(*,'(A,T31,A,F12.6,A)') 'average PC setup', ': ', &
        cumulative_setup_time/dble(solve_count), ' s'
      write(*,'(A,T31,A,F12.6,A)') 'average KSPSolve', ': ', &
        cumulative_solve_time/dble(solve_count), ' s'
      write(*,'(A)') '------------------------------------------------------'
    end if

    if (allocated(pressure_active_mask)) deallocate(pressure_active_mask)
    gauge_scale_ppe = 1.0d0

    call KSPDestroy(ksp_ppe, ierr)
    call check_petsc(ierr, 'KSPDestroy')

    call VecDestroy(x_ppe, ierr)
    call check_petsc(ierr, 'VecDestroy(x)')

    call VecDestroy(rhs_ppe, ierr)
    call check_petsc(ierr, 'VecDestroy(rhs)')
    call VecDestroy(true_residual_ppe, ierr)
    call check_petsc(ierr, 'VecDestroy(true_residual_ppe)')

    if (use_shell) then
      call MatDestroy(A_shell, ierr)
      call check_petsc(ierr, 'MatDestroy(A_shell)')
    end if

    call MatDestroy(P_aij, ierr)
    call check_petsc(ierr, 'MatDestroy(P_aij)')

    if (allocated(pattern_numt)) deallocate(pattern_numt)
    if (allocated(pattern_npart)) deallocate(pattern_npart)
    if (allocated(coo_rows)) deallocate(coo_rows)
    if (allocated(coo_cols)) deallocate(coo_cols)
    if (allocated(coo_values)) deallocate(coo_values)
    if (allocated(rhs_work)) deallocate(rhs_work)
    if (allocated(x_work)) deallocate(x_work)
    if (allocated(shell_numt)) deallocate(shell_numt)
    if (allocated(shell_neighbor_gid)) deallocate(shell_neighbor_gid)
    if (allocated(shell_local_col)) deallocate(shell_local_col)
    if (allocated(shell_diag)) deallocate(shell_diag)
    if (allocated(shell_coeff)) deallocate(shell_coeff)
    gamg_selected_ppe = .false.
    gamg_near_space_set_ppe = .false.
    gamg_shift_ppe = 0.0d0
    gamg_sign_ppe = 1.0d0
    gauge_gid_ppe = -1
    gauge_enabled_ppe = .false.
    gauge_evaluated_ppe = .false.
    gauge_constant_residual_ppe = 0.0d0
    pressure_anchor_count_ppe = 0
    neumann_wall_count_ppe = 0
    dirichlet_wall_count_ppe = 0
    active_pressure_count_ppe = 0

    ppe_initialized = .false.
    nnp_saved = 0
    nnp_ref_saved = 0
    nband_saved = 0
    n_global_saved = 0
  end subroutine destroy_particle_ppe_state

! 解析修了時の解法処理
  subroutine validate_dimensions(nnp, nnp_ref, nband, n_global_particle)
    implicit none

    integer, intent(in) :: nnp, nnp_ref, nband, n_global_particle
    integer :: mpierr

    if (nnp < 1 .or. nnp_ref < nnp .or. nband < 0 .or. &
        n_global_particle < nnp) then
      if (rank_saved == 0) then
        write(*,'(A,4(1X,I0))') 'Invalid PPE dimensions:', &
          nnp, nnp_ref, nband, n_global_particle
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if
  end subroutine validate_dimensions

! 入力サイズチェック
  subroutine validate_saved_dimensions(nnp, nnp_ref, nband, &
                                        n_global_particle)
    implicit none

    integer, intent(in) :: nnp, nnp_ref, nband, n_global_particle
    integer :: mpierr

    if (nnp /= nnp_saved .or. nnp_ref /= nnp_ref_saved .or. &
        nband /= nband_saved .or. &
        n_global_particle /= n_global_saved) then
      if (rank_saved == 0) then
        write(*,'(A)') 'PPE dimensions changed after nst=1.'
        write(*,'(A)') 'Reinitialize the persistent PETSc PPE state.'
      end if
      call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
    end if
  end subroutine validate_saved_dimensions

  subroutine print_omp_and_reuse_info()
    implicit none

    integer :: active_threads, env_length, env_status
    character(len=64) :: omp_num_threads_env

    active_threads = 1
!$omp parallel default(none) shared(active_threads)
!$omp single
    active_threads = omp_get_num_threads()
!$omp end single
!$omp end parallel

    omp_num_threads_env = ''
    call get_environment_variable('OMP_NUM_THREADS', omp_num_threads_env, &
                                  length=env_length, status=env_status)

    if (rank_saved == 0) then
      write(*,'(A)') '-------------- PETSc PPE persistent setup ------------'
      write(*,'(A,T31,A,I0)') 'OpenMP active threads', ': ', active_threads
      if (env_status == 0 .and. env_length > 0) then
        write(*,'(A,T31,A,A)') 'OMP_NUM_THREADS', ': ', &
          trim(omp_num_threads_env(1:env_length))
      end if
      if (use_shell) then
        write(*,'(A,T31,A,A)') 'operator', ': ', 'OpenMP MatShell'
        write(*,'(A,T31,A,A)') 'preconditioning matrix', ': ', &
          'persistent explicit AIJ/COO'
      else
        write(*,'(A,T31,A,A)') 'operator/preconditioner', ': ', &
          'persistent explicit AIJ/COO'
      end if
      if (gamg_selected_ppe .and. use_shell) then
        write(*,'(A,T31,A,ES12.4)') 'GAMG shift relative', ': ', gamg_shift_rel_ppe
      end if
      write(*,'(A,T31,A,I0)') 'PC rebuild interval', ': ', &
        pc_rebuild_interval
      if (pc_rebuild_interval == 0) then
        write(*,'(A,T31,A,A)') 'periodic PC rebuild', ': ', 'disabled'
      end if
      write(*,'(A,T31,A,I0)') 'iteration threshold', ': ', &
        pc_iteration_threshold
      write(*,'(A,T31,A,I0)') 'timing print interval', ': ', &
        timing_print_interval
      if (.not. gauge_evaluated_ppe) then
        write(*,'(A,T31,A,A)') 'pressure gauge', ': ', &
          'pending first operator update'
      else if (gauge_enabled_ppe) then
        write(*,'(A,T31,A,I0)') 'zero-mean pressure DOFs', ': ', &
          active_pressure_count_ppe
      else
        write(*,'(A,T31,A,A)') 'pressure gauge', ': ', &
          'disabled (prescribed pressure exists)'
      end if
      write(*,'(A)') '------------------------------------------------------'
    end if
  end subroutine print_omp_and_reuse_info

  subroutine check_petsc(ierr_in, routine_name)
    implicit none

    PetscErrorCode, intent(in) :: ierr_in
    character(len=*), intent(in) :: routine_name
    integer :: mpierr_local

    if (ierr_in /= 0) then
      write(*,'(A,A,A,I0)') 'PETSc error in ', trim(routine_name), &
        ', error code=', int(ierr_in)
      call MPI_Abort(PETSC_COMM_WORLD, int(ierr_in), mpierr_local)
    end if
  end subroutine check_petsc

end module particle_ppe_reuse_state

! =======================================================================
! OpenMPによるMatShell行列ベクトル積．
! =======================================================================
subroutine particle_ppe_matmult_reuse(A, x, y, ierr)
#include <petsc/finclude/petscksp.h>
  use petscksp
  use omp_lib
  use particle_ppe_reuse_state
  implicit none

  Mat, intent(in) :: A
  Vec, intent(in) :: x
  Vec, intent(inout) :: y
  PetscErrorCode, intent(out) :: ierr

  PetscScalar, pointer :: x_array(:)
  PetscScalar, pointer :: y_array(:)
  PetscScalar :: sum_i, x_mean, y_mean, xj
  integer :: i, j, local_col
  real(8) :: t0

  ierr = 0
  t0 = omp_get_wtime()

  call VecGetArrayReadF90(x, x_array, ierr)
  if (ierr /= 0) return

  call VecGetArrayF90(y, y_array, ierr)
  if (ierr /= 0) then
    call VecRestoreArrayReadF90(x, x_array, ierr)
    return
  end if

  x_mean = 0.0d0
  if (gauge_enabled_ppe) then
    x_mean = sum(x_array, mask=pressure_active_mask)/dble(active_pressure_count_ppe)
  end if

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_saved,shell_numt,shell_local_col,shell_diag,shell_coeff, &
!$omp        x_array,y_array,gauge_enabled_ppe,pressure_active_mask,x_mean) &
!$omp private(i,j,local_col,sum_i,xj)
  do i = 1, nnp_saved
    xj = x_array(i)
    if (gauge_enabled_ppe .and. pressure_active_mask(i)) xj = xj - x_mean
    sum_i = shell_diag(i)*xj
    do j = 1, shell_numt(i)
      local_col = shell_local_col(j,i)
      xj = x_array(local_col)
      if (gauge_enabled_ppe .and. pressure_active_mask(local_col)) xj = xj - x_mean
      sum_i = sum_i + shell_coeff(j,i)*xj
    end do
    y_array(i) = sum_i
  end do
!$omp end parallel do

  if (gauge_enabled_ppe) then
    y_mean = sum(y_array, mask=pressure_active_mask)/dble(active_pressure_count_ppe)
    where (pressure_active_mask)
      y_array = y_array - y_mean + gauge_scale_ppe*x_mean
    end where
  end if

  call VecRestoreArrayF90(y, y_array, ierr)
  if (ierr /= 0) return

  call VecRestoreArrayReadF90(x, x_array, ierr)
  if (ierr /= 0) return

  shell_matmult_calls = shell_matmult_calls + 1
  shell_matmult_time = shell_matmult_time + omp_get_wtime()-t0
end subroutine particle_ppe_matmult_reuse

! =======================================================================
! MatShellの対角成分取得．
! =======================================================================
subroutine particle_ppe_get_diagonal_reuse(A, d, ierr)
#include <petsc/finclude/petscksp.h>
  use petscksp
  use particle_ppe_reuse_state
  implicit none

  Mat, intent(in) :: A
  Vec, intent(inout) :: d
  PetscErrorCode, intent(out) :: ierr

  PetscScalar, pointer :: d_array(:)
  integer :: i, j, k
  PetscScalar, allocatable :: row_sum(:), col_sum(:)
  PetscScalar :: total_sum
  real(8) :: inv_n

  ierr = 0
  call VecGetArrayF90(d, d_array, ierr)
  if (ierr /= 0) return

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_saved,shell_diag,d_array) private(i)
  do i = 1, nnp_saved
    d_array(i) = shell_diag(i)
  end do
!$omp end parallel do

  if (gauge_enabled_ppe) then
    allocate(row_sum(nnp_saved), col_sum(nnp_saved))
    row_sum = 0.0d0
    col_sum = 0.0d0
    do i = 1, nnp_saved
      if (.not. pressure_active_mask(i)) cycle
      row_sum(i) = shell_diag(i)
      col_sum(i) = col_sum(i) + shell_diag(i)
      do j = 1, shell_numt(i)
        k = shell_local_col(j,i)
        if (.not. pressure_active_mask(k)) cycle
        row_sum(i) = row_sum(i) + shell_coeff(j,i)
        col_sum(k) = col_sum(k) + shell_coeff(j,i)
      end do
    end do
    total_sum = sum(row_sum)
    inv_n = 1.0d0/dble(active_pressure_count_ppe)
    where (pressure_active_mask)
      d_array = d_array - inv_n*(row_sum+col_sum) + &
                inv_n*(inv_n*total_sum+gauge_scale_ppe)
    end where
    deallocate(row_sum,col_sum)
  end if
  call VecRestoreArrayF90(d, d_array, ierr)
end subroutine particle_ppe_get_diagonal_reuse

! =======================================================================
! 永続ソルバーの呼び出し口．

! 呼び出し時の最終引数は時間ステップnst．
! =======================================================================
subroutine solve_poisson_particle(nnp, nnp_ref, nband, n_global_particle, &
                                  b, solution, hij, numt, npart, npres, &
                                  gid, iter, num_iter, nst)
#include <petsc/finclude/petscksp.h>
  use petscksp
  use omp_lib
  use particle_ppe_reuse_state
  implicit none

  integer, intent(in) :: nnp, nnp_ref, nband, n_global_particle, nst
  integer, intent(in) :: numt(nnp)
  integer, intent(in) :: npart(nband,nnp)
  integer, intent(in) :: npres(nnp_ref)
  integer, intent(in) :: gid(nnp_ref)

  real(8), intent(in)    :: b(nnp)
  real(8), intent(in)    :: hij(nband+1,nnp)
  real(8), intent(inout) :: solution(nnp_ref)

  integer, intent(out)   :: iter
  integer, intent(inout) :: num_iter

  PetscErrorCode     :: ierr
  PetscInt           :: its
  PetscReal          :: residual_norm, true_norm, true_limit, projected_rhs_norm
  KSPConvergedReason :: reason
  PetscScalar, pointer :: x_array(:)

  integer :: i, j, k, mpierr
  real(8) :: local_p_sum, global_p_sum, pressure_mean
  real(8) :: raw_r, raw_sum, raw_norm2, raw_mean, projected_norm2, rhs_norm2
  logical :: rebuild_pc, gauge_changed, retried, accepted
  logical :: gauge_was_evaluated
  logical :: matrix_values_updated
  logical :: print_timing
  real(8) :: t_total, t0
  real(8) :: time_init_other, time_prealloc
  real(8) :: time_update, time_values, time_vectors
  real(8) :: time_pc_setup, time_solve, time_info_copy
  real(8) :: matmult_time, solve_without_matmult
  integer :: matmult_calls

  iter = -1
  num_iter = 0

  t_total = omp_get_wtime()
  time_init_other = 0.0d0
  time_prealloc = 0.0d0
  time_update = 0.0d0
  time_values = 0.0d0
  time_vectors = 0.0d0
  time_pc_setup = 0.0d0
  time_solve = 0.0d0
  time_info_copy = 0.0d0
  gauge_changed = .false.
  gauge_was_evaluated = .false.
  retried = .false.
  matrix_values_updated = .false.

  if (nst == 1) then
    call initialize_particle_ppe(nnp, nnp_ref, nband, &
                                  n_global_particle, numt, npart, gid)
    time_init_other = init_other_time
    time_prealloc = init_prealloc_time
  else if (.not. ppe_initialized) then
    write(*,'(A,I0)') 'solve_poisson_particle called before nst=1, nst=', nst
    call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
  end if

  call validate_saved_dimensions(nnp, nnp_ref, nband, n_global_particle)
  call validate_fixed_topology(nnp, nnp_ref, nband, numt, npart, gid)

  t0 = omp_get_wtime()
  gauge_was_evaluated = gauge_evaluated_ppe
  call update_pressure_gauge(npres, gid, hij, gauge_changed)
  if ((.not. gauge_was_evaluated .or. gauge_changed) .and. &
      rank_saved == 0) then
    write(*,'(A,I0)') 'PPE active pressure DOFs = ', &
      active_pressure_count_ppe
    write(*,'(A,I0)') 'PPE Neumann DOFs = ', &
      neumann_wall_count_ppe
    write(*,'(A,I0)') 'PPE Dirichlet pressure DOFs = ', &
      dirichlet_wall_count_ppe
    write(*,'(A,I0)') 'PPE pressure anchors = ', &
      pressure_anchor_count_ppe
    write(*,'(A,ES12.4)') 'PPE constant-mode residual = ', &
      gauge_constant_residual_ppe

    if (gauge_enabled_ppe) then
      write(*,'(A,I0)') 'PPE full-Neumann zero-mean constraint active, DOFs = ', &
        active_pressure_count_ppe
      if (gauge_constant_residual_ppe > 1.0d-10) then
        write(*,'(A)') &
          'WARNING: full-Neumann data were detected, but A_active*1 is not zero.'
        write(*,'(A)') &
          'Check the Neumann diagonal contribution in make_ppe_pressure_row.'
      end if
    else
      write(*,'(A)') &
        'PPE gauge disabled: prescribed pressure exists.'
    end if
  end if
  call configure_pressure_projection(npres, gauge_changed)
  call update_operator_and_rhs(b, solution, hij, npres)
  time_update = omp_get_wtime()-t0

  ! 前処理の再利用を先に判定する．MatShellでは演算子を毎回更新し，P_aijは前処理再構築時のみ更新する．明示AIJではP_aijが演算子も兼ねるため毎回更新する．
  rebuild_pc = should_rebuild_pc(nst, gauge_changed)

  t0 = omp_get_wtime()
  if ((.not. use_shell) .or. rebuild_pc) then
    call upload_ppe_preconditioning_matrix()
    matrix_values_updated = .true.
  end if
  time_values = omp_get_wtime()-t0

  t0 = omp_get_wtime()
  call load_petsc_vectors()
  time_vectors = omp_get_wtime()-t0

  t0 = omp_get_wtime()
  if (rebuild_pc) then
    call KSPSetReusePreconditioner(ksp_ppe, PETSC_FALSE, ierr)
    call check_petsc(ierr, 'KSPSetReusePreconditioner(FALSE)')

    call KSPSetUp(ksp_ppe, ierr)
    call check_petsc(ierr, 'KSPSetUp(rebuild)')

    last_pc_build_nst = nst
    force_rebuild_next = .false.
    pc_build_count = pc_build_count + 1
  else
    call KSPSetReusePreconditioner(ksp_ppe, PETSC_TRUE, ierr)
    call check_petsc(ierr, 'KSPSetReusePreconditioner(TRUE)')
  end if
  time_pc_setup = omp_get_wtime()-t0

  call reset_shell_timing()

  t0 = omp_get_wtime()
  call KSPSolve(ksp_ppe, rhs_ppe, x_ppe, ierr)
  call check_petsc(ierr, 'KSPSolve')
  call KSPGetConvergedReason(ksp_ppe, reason, ierr)
  call check_petsc(ierr, 'KSPGetConvergedReason')
  call verify_ppe_solution(reason, accepted, true_norm, true_limit, projected_rhs_norm)
  time_solve = omp_get_wtime()-t0

  ! 再利用した前処理で失敗した場合は再構築して再試行する（偽収束を含む）．
  if (.not. accepted .and. .not. rebuild_pc) then
    retried = .true.

    call load_petsc_vectors()

    ! 再利用した前処理で失敗した場合，最新COO係数をP_aijに登録してから再構築する．
    if (.not. matrix_values_updated) then
      t0 = omp_get_wtime()
      call upload_ppe_preconditioning_matrix()
      time_values = time_values + omp_get_wtime()-t0
      matrix_values_updated = .true.
    end if

    t0 = omp_get_wtime()
    call KSPSetReusePreconditioner(ksp_ppe, PETSC_FALSE, ierr)
    call check_petsc(ierr, 'KSPSetReusePreconditioner(FALSE retry)')
    call KSPSetUp(ksp_ppe, ierr)
    call check_petsc(ierr, 'KSPSetUp(retry)')
    time_pc_setup = time_pc_setup + omp_get_wtime()-t0

    last_pc_build_nst = nst
    pc_build_count = pc_build_count + 1
    rebuild_pc = .true.

    t0 = omp_get_wtime()
    call KSPSolve(ksp_ppe, rhs_ppe, x_ppe, ierr)
    call check_petsc(ierr, 'KSPSolve(retry)')
    call KSPGetConvergedReason(ksp_ppe, reason, ierr)
    call check_petsc(ierr, 'KSPGetConvergedReason(retry)')
    call verify_ppe_solution(reason, accepted, true_norm, true_limit, projected_rhs_norm)
    time_solve = time_solve + omp_get_wtime()-t0
  end if

  matmult_time = shell_matmult_time
  matmult_calls = shell_matmult_calls

  t0 = omp_get_wtime()

  call KSPGetIterationNumber(ksp_ppe, its, ierr)
  call check_petsc(ierr, 'KSPGetIterationNumber')

  call KSPGetResidualNorm(ksp_ppe, residual_norm, ierr)
  call check_petsc(ierr, 'KSPGetResidualNorm')

  num_iter = int(its)
  previous_iterations = int(its)

  if (pc_iteration_threshold > 0 .and. previous_iterations > &
      pc_iteration_threshold) then
    force_rebuild_next = .true.
  else
    force_rebuild_next = .false.
  end if

  if (accepted) then
    call VecGetArrayReadF90(x_ppe, x_array, ierr)
    call check_petsc(ierr, 'VecGetArrayReadF90(x)')

!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp,solution,x_array,gauge_enabled_ppe,pressure_active_mask) private(i)
    do i = 1, nnp
      if (gauge_enabled_ppe .and. .not. pressure_active_mask(i)) cycle
      solution(i) = real(x_array(i),kind=8)
    end do
!$omp end parallel do

    call VecRestoreArrayReadF90(x_ppe, x_array, ierr)
    call check_petsc(ierr, 'VecRestoreArrayReadF90(x)')
    if (gauge_enabled_ppe) then
      local_p_sum = 0.0d0
      do i = 1, nnp
        if (npres(i) == NPRES_ACTIVE) local_p_sum = local_p_sum + solution(i)
      end do
      call MPI_Allreduce(local_p_sum, global_p_sum, 1, MPI_DOUBLE_PRECISION, &
                         MPI_SUM, PETSC_COMM_WORLD, mpierr)
      if (mpierr /= 0) error stop 'MPI_Allreduce failed: pressure mean'
      pressure_mean = global_p_sum/dble(active_pressure_count_ppe)
      do i = 1, nnp
        if (npres(i) == NPRES_ACTIVE) solution(i) = solution(i)-pressure_mean
      end do
    end if
    iter = 0
  else
    iter = int(reason)
    if (iter >= 0) iter = -1  ! KSPは収束したが真の残差検証に失敗
    force_rebuild_next = .true.
    if (rank_saved == 0) then
      write(*,'(A,I0,A,I0,A,ES14.6)') 'PETSc KSP failed: reason=', &
        int(reason), ', iterations=', int(its), ', residual=', residual_norm
    end if
  end if

  time_info_copy = omp_get_wtime()-t0
  t_total = omp_get_wtime()-t_total

  solve_count = solve_count + 1
  cumulative_total_time = cumulative_total_time + t_total
  cumulative_setup_time = cumulative_setup_time + time_pc_setup
  cumulative_solve_time = cumulative_solve_time + time_solve

  solve_without_matmult = max(0.0d0,time_solve-matmult_time)

  print_timing = (nst <= 3)
  if (timing_print_interval > 0) then
    if (mod(nst,timing_print_interval) == 0) print_timing = .true.
  end if
  if (retried .or. .not. accepted) print_timing = .true.

  if (gauge_enabled_ppe .and. verify_true_residual_ppe .and. print_timing .and. rank_saved == 0) then
    write(*,'(A,ES14.6)') 'PPE true residual L2 = ', true_norm
    write(*,'(A,ES14.6)') 'PPE true residual target = ', true_limit
    write(*,'(A,ES14.6)') 'PPE projected RHS L2 = ', projected_rhs_norm
    if (projected_rhs_norm > 0.0d0) then
      write(*,'(A,ES14.6)') 'PPE true relative residual = ', true_norm/projected_rhs_norm
    end if
  end if

  if (gauge_enabled_ppe .and. accepted .and. print_timing .and. rank_saved == 0) then
    raw_sum = 0.0d0
    raw_norm2 = 0.0d0
    rhs_norm2 = 0.0d0
!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp,pressure_active_mask,shell_diag,shell_numt,shell_local_col,shell_coeff,solution,rhs_work) &
!$omp private(i,j,k,raw_r) reduction(+:raw_sum,raw_norm2,rhs_norm2)
    do i = 1, nnp
      if (.not. pressure_active_mask(i)) cycle
      raw_r = -real(rhs_work(i),kind=8) + real(shell_diag(i),kind=8)*solution(i)
      do j = 1, shell_numt(i)
        k = shell_local_col(j,i)
        raw_r = raw_r + real(shell_coeff(j,i),kind=8)*solution(k)
      end do
      raw_sum = raw_sum + raw_r
      raw_norm2 = raw_norm2 + raw_r**2
      rhs_norm2 = rhs_norm2 + real(rhs_work(i),kind=8)**2
    end do
!$omp end parallel do
    raw_mean = raw_sum/dble(active_pressure_count_ppe)
    ! 元の残差と定数成分を別々に出力する．射影残差の計算で近い二乗ノルム同士の減算を避ける．
    projected_norm2 = 0.0d0
!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp,pressure_active_mask,shell_diag,shell_numt,shell_local_col,shell_coeff,solution,rhs_work,raw_mean) &
!$omp private(i,j,k,raw_r) reduction(+:projected_norm2)
    do i = 1, nnp
      if (.not. pressure_active_mask(i)) cycle
      raw_r = -real(rhs_work(i),kind=8) + real(shell_diag(i),kind=8)*solution(i)
      do j = 1, shell_numt(i)
        k = shell_local_col(j,i)
        raw_r = raw_r + real(shell_coeff(j,i),kind=8)*solution(k)
      end do
      projected_norm2 = projected_norm2 + (raw_r-raw_mean)**2
    end do
!$omp end parallel do
    write(*,'(A,ES14.6)') 'PPE raw residual L2 = ',sqrt(raw_norm2)
    write(*,'(A,ES14.6)') 'PPE projected residual L2 = ',sqrt(projected_norm2)
    write(*,'(A,ES14.6)') 'PPE raw residual mean (A*p-b) = ',raw_mean
    write(*,'(A,ES14.6)') 'PPE original active RHS L2 = ',sqrt(rhs_norm2)
    write(*,'(A,ES14.6)') 'PPE active pressure mean = ', &
      sum(solution(1:nnp), mask=pressure_active_mask)/dble(active_pressure_count_ppe)
  end if

  if (rank_saved == 0 .and. print_timing) then
    call print_reuse_timing(nst, int(its), rebuild_pc, retried, &
                            time_init_other, time_prealloc, time_update, &
                            time_values, time_vectors, time_pc_setup, &
                            time_solve, matmult_time, matmult_calls, &
                            solve_without_matmult, time_info_copy, t_total)
  end if

  ! 再試行と真の残差検証の完了後に-ksp_error_if_not_convergedを適用する．
  if (.not. accepted .and. error_on_failure_ppe) then
    if (rank_saved == 0) write(*,'(A,I0)') 'PPE final solve rejected at nst=', nst
    call MPI_Abort(PETSC_COMM_WORLD, 1, mpierr)
  end if
end subroutine solve_poisson_particle

! =======================================================================
! 時間計測結果を整形して出力する．
! =======================================================================
subroutine print_reuse_timing(nst, iterations, rebuilt, retried, &
                              t_init, t_prealloc, t_update, t_values, &
                              t_vectors, t_setup, t_solve, t_matmult, &
                              matmult_calls, t_without_matmult, &
                              t_copy, t_total)
#include <petsc/finclude/petscksp.h>
  use petscksp
  use particle_ppe_reuse_state
  implicit none

  integer, intent(in) :: nst, iterations, matmult_calls
  logical, intent(in) :: rebuilt, retried
  real(8), intent(in) :: t_init, t_prealloc, t_update, t_values
  real(8), intent(in) :: t_vectors, t_setup, t_solve, t_matmult
  real(8), intent(in) :: t_without_matmult, t_copy, t_total

  real(8) :: per_iteration, per_matmult
  character(len=32) :: pc_action

  if (iterations > 0) then
    per_iteration = t_solve/dble(iterations)
  else
    per_iteration = 0.0d0
  end if

  if (matmult_calls > 0) then
    per_matmult = t_matmult/dble(matmult_calls)
  else
    per_matmult = 0.0d0
  end if

  if (rebuilt) then
    pc_action = 'rebuilt'
  else
    pc_action = 'reused'
  end if
  if (retried) pc_action = 'rebuilt after retry'

  write(*,'(A)') '----------- PETSc PPE persistent shell/AIJ -----------'
  write(*,'(A,T31,A,I0)') 'nst', ': ', nst
  write(*,'(A,T31,A,I0)') 'KSP iterations', ': ', iterations
  write(*,'(A,T31,A,A)') 'PC action', ': ', trim(pc_action)
  write(*,'(A,T31,A,I0)') 'last PC build nst', ': ', last_pc_build_nst

  call print_timing_stage('initialization other', t_init, t_total)
  call print_timing_stage('MatSetPreallocationCOO', t_prealloc, t_total)
  call print_timing_stage('operator/RHS update', t_update, t_total)
  call print_timing_stage('MatSetValuesCOO', t_values, t_total)
  call print_timing_stage('vector load', t_vectors, t_total)
  call print_timing_stage('KSPSetUp / PC construction', t_setup, t_total)
  call print_timing_stage('KSPSolve', t_solve, t_total)
  write(*,'(A,T31,A,ES12.4,A)') 'KSPSolve / iteration', ': ', &
    per_iteration, ' s'
  write(*,'(A,T31,A,F12.6,A,I0,A)') 'Shell MatMult total', ': ', &
    t_matmult, ' s  (', matmult_calls, ' calls)'
  write(*,'(A,T31,A,ES12.4,A)') 'Shell MatMult / call', ': ', &
    per_matmult, ' s'
  write(*,'(A,T31,A,F12.6,A)') 'KSPSolve minus MatMult', ': ', &
    t_without_matmult, ' s'
  call print_timing_stage('result/solution copy', t_copy, t_total)
  write(*,'(A,T31,A,F12.6,A)') 'TOTAL', ': ', t_total, ' s'
  write(*,'(A)') '------------------------------------------------------'
end subroutine print_reuse_timing

subroutine print_timing_stage(label, value, total)
  implicit none

  character(len=*), intent(in) :: label
  real(8), intent(in) :: value, total
  real(8) :: percentage

  if (total > 0.0d0) then
    percentage = 100.0d0*value/total
  else
    percentage = 0.0d0
  end if

  write(*,'(A,T31,A,F12.6,A,F7.2,A)') trim(label), ': ', value, &
    ' s  (', percentage, '%)'
end subroutine print_timing_stage

! =======================================================================
! =======================================================================
subroutine finalize_poisson_particle()
  use particle_ppe_reuse_state
  implicit none

  call destroy_particle_ppe_state(.true.)
end subroutine finalize_poisson_particle

! =======================================================================
! =======================================================================
subroutine prepare_np_state_before_ppe(nnp_ref, mpn, p_bound, old_npres, npres)
  use particle_ppe_reuse_state, only: NPRES_DIRICHLET, NPRES_ACTIVE, NPRES_NEUMANN
  use mpn_code, only: MPN_BOX, BOX_NEUMANN, BOX_DIRICHLET
  implicit none
  integer, intent(in)  :: nnp_ref
  integer, intent(in)  :: mpn(nnp_ref), p_bound(nnp_ref), old_npres(nnp_ref)
  integer, intent(out) :: npres(nnp_ref)
  integer :: i
!$omp parallel do default(none) schedule(static) &
!$omp shared(nnp_ref,mpn,p_bound,old_npres,npres) private(i)
  do i = 1, nnp_ref
    if (mpn(i) == MPN_BOX) then
      if (p_bound(i) == BOX_NEUMANN) then
        npres(i) = NPRES_NEUMANN
      else if (p_bound(i) == BOX_DIRICHLET) then
        npres(i) = NPRES_DIRICHLET
      else
        npres(i) = -999
      end if
    else
      if (old_npres(i) == 1) then
        npres(i) = NPRES_ACTIVE
      else
        npres(i) = NPRES_DIRICHLET
      end if
    end if
  end do
!$omp end parallel do
end subroutine prepare_np_state_before_ppe

! 呼び出し前に圧力自由度を分類し，既知圧力を解配列に，Neumann寄与を右辺と係数に設定する．
