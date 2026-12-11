! =============================================================================
! 自作BiCGSTAB（背景セルMG前処理）によるPPEの求解．
! solve_poisson_particle（PETSc版）と同じ引数・同じ意味で差し替えられる．
!   npres(i) = 1 : 未知数（有効）
!   npres(i) = 0 : Dirichlet（既知値は solution(i)．寄与は右辺へ移項）
!   npres(i) = 2 : Neumann壁（係数に含めない．寄与は b に組み込み済み）
! Dirichlet自由度が1つもなければ全Neumannとして，平均除去（deflation）で解く．
! =============================================================================
subroutine solve_poisson_own(nnp, nnp_ref, nband, b, solution, hij, numt, npart, &
                             npres, iter, num_iter, nst)
  use omp_lib
  use mod_bicg_opts

  implicit none

  integer, intent(in)    :: nnp, nnp_ref, nband, nst
  integer, intent(in)    :: numt(nnp), npart(nband,nnp), npres(nnp_ref)
  real(8), intent(in)    :: b(nnp), hij(nband+1,nnp)
  real(8), intent(inout) :: solution(nnp_ref)
  integer, intent(out)   :: iter
  integer, intent(inout) :: num_iter

  real(8), allocatable, save :: rhs(:), hii(:), hij_w(:,:), sol_save(:)
  real(8), allocatable, save :: cgr(:), cgr0(:), cgp(:), cgv(:), cgt(:)
  real(8), allocatable, save :: cgpd(:), cgs(:), cgsd(:), zerone(:)
  integer, allocatable, save :: flag_active(:)
  integer, save :: nnp_saved = 0

  integer :: i, j, k, n_dir, n_act
  real(8) :: s, mean
  real(8) :: t0

  if (nnp_saved /= nnp) then
    if (allocated(rhs)) deallocate(rhs, hii, hij_w, sol_save, cgr, cgr0, cgp, cgv, cgt, &
                                   cgpd, cgs, cgsd, zerone, flag_active)
    allocate(rhs(nnp), hii(nnp), hij_w(nband+1,nnp), sol_save(nnp_ref))
    allocate(cgr(nnp), cgr0(nnp), cgp(nnp), cgv(nnp), cgt(nnp), cgpd(nnp), cgs(nnp), cgsd(nnp))
    allocate(zerone(nnp_ref), flag_active(nnp))
    flag_active = 1
    nnp_saved = nnp
  end if

  t0 = omp_get_wtime()

  ! 圧力基準の有無：Dirichletが無ければ全Neumann
  n_dir = 0
  n_act = 0
!$OMP parallel do default(shared) private(i) reduction(+:n_dir,n_act)
  do i = 1, nnp
    if (npres(i) == 0) n_dir = n_dir + 1
    if (npres(i) == 1) n_act = n_act + 1
  end do
!$OMP end parallel do
  bicg_deflate = (n_dir == 0)

  ! 右辺：Dirichlet近傍の既知圧力を移項．bicgstabは行列を詰め替えるため，係数は複製を渡す．
!$OMP parallel do default(shared) private(i,j,k,s)
  do i = 1, nnp
    hij_w(:,i) = hij(:,i)
    hii(i)     = hij(numt(i)+1,i)
    sol_save(i) = solution(i)
    if (npres(i) == 1) then
      s = b(i)
      do j = 1, numt(i)
        k = npart(j,i)
        if (npres(k) == 0) s = s - hij(j,i)*solution(k)
      end do
      rhs(i) = s
    else
      rhs(i) = 0.d0
    end if
  end do
!$OMP end parallel do

  call bicgstab( nnp, nnp_ref, rhs, solution, hii, hij_w, numt, npart, nband, &
                 cgr, cgr0, cgp, cgv, cgt, cgpd, cgs, cgsd, &
                 zerone, npres, iter, 0, num_iter, flag_active )

  ! 有効でない自由度の値は変更しない（右辺が0で早期終了した場合に0へ上書きされるのを防ぐ）
!$OMP parallel do default(shared) private(i)
  do i = 1, nnp
    if (npres(i) /= 1) solution(i) = sol_save(i)
  end do
!$OMP end parallel do

  ! 全Neumannは平均0に正規化（PETSc版と同じ）
  if (bicg_deflate .and. n_act > 0) then
    mean = 0.d0
    do i = 1, nnp
      if (npres(i) == 1) mean = mean + solution(i)
    end do
    mean = mean/dble(n_act)
    do i = 1, nnp
      if (npres(i) == 1) solution(i) = solution(i) - mean
    end do
  end if

  if (iter /= 0) write(*,'(A,I0,A,I0)') 'solve_poisson_own: not converged, iter=', iter, ' nst=', nst
  if (nst <= 3 .or. mod(nst,100) == 0) &
    write(*,'(A,I0,A,I0,A,F10.6,A)') 'PPE(own) nst=', nst, ' iterations=', num_iter, &
        ' time=', omp_get_wtime()-t0, ' s'
end subroutine solve_poisson_own
