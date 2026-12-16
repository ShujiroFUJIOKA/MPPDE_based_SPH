! MPPDEによるALE粒子移動速度の計算
module mod_sph_calc_ale_vel
  use mod_petsc_solver, only: petsc_particle_solver, select_solver, &
       solve_particle_system, destroy_particle_solver
  implicit none
  type(petsc_particle_solver), save :: mppde_petsc
  character(len=16), save :: mppde_backend = ""
  logical, save :: stats_open = .false.
  private
  public :: calc_ale_vel, finalize_mppde_solver
  contains

subroutine calc_ale_vel(nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer,intent(in) :: nst

  integer :: i, iter, ist, ien
  integer :: flag_mppde
  integer :: flag_switch
  real(8), allocatable :: x_petsc(:,:), b_petsc(:,:)
  real(8) :: skip_tol
  logical :: skipped


  flag_mppde = 0
  flag_switch = 0
  if(mppde_switch) flag_mppde = 1

! ==========================================================
! MPPDE係数行列の構築
! ==========================================================
!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,nst) &
!$OMP shared(mat_diag,mat_coef,numt) &
!$OMP shared(sol_mppde,rhs_mppde,pnorm,ndim) &
!$OMP shared(mppde_row_type,B_STEP,dx,xyz_comp) &
!$OMP private(i)
!$OMP do
  do i = 1,n_particle

    mppde_row_type(i) = 1
    if(mpn(i).eq.MPN_FLUID)then
      call assemble_mppde_particle(i,nst)
    else
        mat_diag(i) = 1.d0
        mat_coef(:,i) = 0.d0
        mat_coef(numt(i)+1,i) = 1.d0
        sol_mppde(ndim*(i-1)+1:ndim*i) = 0.d0
        rhs_mppde(ndim*(i-1)+1:ndim*i) = 0.d0
      mppde_row_type(i) = 0
    endif
  enddo
!$OMP end do
!$OMP end parallel

! ==========================================================
! MPPDEの求解
! ==========================================================

  if (mppde_backend == '') call select_solver('mppde_',mppde_backend)
  if (mppde_backend == 'own') then
    call bicgstab_w( &
          n_particle, n_particle, ndim*n_particle, &
          rhs_mppde, sol_mppde, &
          mat_diag, mat_coef, &
          numt, kpart, max_neighbor, &
          cgr_w, cgr0_w, &
          cgp_w, cgv_w, &
          cgt_w, cgpd_w, &
          cgs_w, cgsd_w, &
          zerone_w, mppde_row_type, &
          iter, nsurf, num_iter,flag_mppde,flag_switch )
  else
    allocate(x_petsc(ndim,n_particle),b_petsc(ndim,n_particle))
    x_petsc = reshape(sol_mppde(1:ndim*n_particle),shape(x_petsc))
    b_petsc = reshape(rhs_mppde(1:ndim*n_particle),shape(b_petsc))
    skip_tol = 0.d0
    if (mppde_switch) skip_tol = 1.d-1
    call solve_particle_system(mppde_petsc,'mppde_',nst, &
         numt(1:n_particle),kpart(:,1:n_particle),x_petsc,b_petsc,iter,num_iter, &
         diag_scalar=mat_diag(1:n_particle),off_scalar=mat_coef(:,1:n_particle), &
         active=mppde_row_type(1:n_particle)/=0,skip_tol=skip_tol,skipped=skipped)
    if (iter /= 0) error stop 'MPPDE PETSc solve failed'
    sol_mppde(1:ndim*n_particle) = reshape(x_petsc,[ndim*n_particle])
    flag_switch = merge(1,0,skipped)
    deallocate(x_petsc,b_petsc)
  endif
  if (nst == 1) then
    open(unit=50, file='mppde_stats.csv', status='replace', action='write')
    stats_open = .true.
    write(50, '(A)') 't_real,nst,flag_switch,num_iter'
  endif

  ! MPPDEの反復回数と求解省略フラグをCSVに出力する．
  write(50, '(1PE20.12, ",", I10, ",", I5, ",", I10)') dt*nst, nst, flag_switch, num_iter

! ==========================================================
! MPPDE速度の格納と履歴の更新
! ==========================================================
!$OMP parallel default(none) &
!$OMP shared(n_particle,sol_mppde) &
!$OMP shared(sol_mppde_old,sol_mppde_old2) &
!$OMP shared(vel_ale,ndim) &
!$OMP private(i,ist,ien)
!$OMP do
  do i = 1,n_particle

    ist = ndim*(i-1)+1
    ien = ndim*i
  
    vel_ale(1:ndim,i) = sol_mppde(ist:ien)
  
    sol_mppde_old2(ist:ien) = sol_mppde_old(ist:ien)
    sol_mppde_old (ist:ien) = sol_mppde(ist:ien)
  
  enddo
  !$OMP end do
  !$OMP end parallel

  return

end subroutine calc_ale_vel

subroutine assemble_mppde_particle(i,nst)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i, nst

  real(8), parameter :: c_tau_ale = 5.d-2
  real(8), parameter :: lambda    = 0.d0

  integer :: j, k, ist, ien, n
  real(8) :: tau_mppde
  real(8) :: vol_k, wij, coef, cij
  real(8) :: dxyz_comp(ndim), dxyz_ref(ndim), xij(ndim)
  real(8) :: rhs_i(ndim), grad_monitor(ndim)
  real(8) :: vecp(n_basis)
  real(8) :: H_rs(n_basis,n_basis)
  real(8) :: matM(n_basis,n_basis)
  real(8) :: invM(n_basis,n_basis)
  real(8) :: identity(n_basis,n_basis)
  real(8) :: ppT(n_basis,n_basis)
  real(8) :: deriv_coef(n_basis)
  real(8) :: grad_coef(ndim,numt(i)), lap_coef(numt(i))
  ! 時間外挿係数
  ! 0.0：前ステップの解を使用
  ! 0.5：緩和付き線形外挿
  ! 1.0：線形外挿
  real(8), parameter :: theta_w = 1.d0

  ! 2次元Taylor基底の順序はモニター評価と同じ：
  ! 基底の順序：1:x，2:y，3:xx，4:yy，5:xy．

  tau_mppde = c_tau_ale
  ist = ndim*(i-1) + 1
  ien = ndim*i

  sol_mppde(ist:ien) = 0.d0
  rhs_mppde(ist:ien)  = 0.d0
  rhs_out(1:ndim,i) = 0.d0
  mat_diag(i)   = 0.d0
  mat_coef(:,i) = 0.d0
  matM = 0.d0
  H_rs = 0.d0
  invM = 0.d0
  identity = 0.d0
  rhs_i = 0.d0
  grad_monitor = 0.d0
  grad_coef = 0.d0
  lap_coef = 0.d0

  call set_H_rs(H_rs)
  do n = 1, n_basis
    identity(n,n) = 1.d0
  enddo

  ! ------------------------------------------------------------
  ! 第1ループ：計算空間の固定重みを使用し，
  ! 多項式基底は参照座標の差から構成する．
  ! モニター評価と同様のLS行列構築手順．
  ! ------------------------------------------------------------
  do j = 1, numt(i)
    k = kpart(j,i)

    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_comp(1:ndim,i)
    dxyz_ref(:) = xyz_ref(1:ndim,k) - xyz_ref(1:ndim,i)

    vol_k = fmass(k)/rho(k)  ! 時間変化しないことを仮定
    call weight_ls(dxyz_comp,wij)
    coef = vol_k*wij

    call set_vecp_LS(dxyz_ref,vecp)
    call tensor_product(vecp,vecp,ppT)
    matM(:,:) = matM(:,:) + coef*ppT(:,:)
  enddo

  ! 既存の求解処理でLS逆行列を計算する．
  ! 微分の尺度変換行列H_rsを左から乗じる．
  call calc_ls_operator(n_basis, matM, identity, invM, 'MPPDE LS')

  ! ------------------------------------------------------------
  ! 第2ループ：参照座標に関する微分係数の計算．
  ! grad(phi)_i = sum_j grad_coef(:,j) * (phi_j-phi_i)
  ! lap(phi)_i  = sum_j lap_coef(j) * (phi_j-phi_i)
  ! ------------------------------------------------------------
  do j = 1, numt(i)
    k = kpart(j,i)

    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_comp(1:ndim,i)
    dxyz_ref(:) = xyz_ref(1:ndim,k) - xyz_ref(1:ndim,i)

    vol_k = fmass(k)/rho(k)
    call weight_ls(dxyz_comp,wij)
    coef = vol_k*wij
    call set_vecp_LS(dxyz_ref,vecp)

    deriv_coef(:) = coef*matmul(H_rs,matmul(invM,vecp))
    grad_coef(1:ndim,j) = deriv_coef(1:ndim)
    lap_coef(j) = sum(deriv_coef(ndim+1:2*ndim))

    grad_monitor(:) = grad_monitor(:) &
       + grad_coef(:,j)*(monitor(k)-monitor(i))
  enddo

  ! ------------------------------------------------------------
  ! 第3ループ：div_X(M grad_X phi)の強形式LS-SPH離散化．
  ! sum_j Cij*(wi-wj) = (1/tau)*sum_j Cij*(xj-xi)
  ! 係数行列の格納形式は従来と同じ．
  ! ------------------------------------------------------------
  do j = 1, numt(i)
    k = kpart(j,i)

    cij = monitor(i)*lap_coef(j) &
          + dot_product(grad_monitor,grad_coef(:,j))

    xij(:) = xyz_phys(1:ndim,k) - xyz_phys(1:ndim,i)
    rhs_i(:) = rhs_i(:) + cij*xij(:)

    mat_diag(i) = mat_diag(i) + cij
    mat_coef(j,i) = -cij
  enddo

  mat_diag(i) = mat_diag(i) + lambda
  mat_coef(numt(i)+1,i) = mat_diag(i)

  rhs_mppde(ist:ien) = rhs_i(:)/tau_mppde
  rhs_out(1:ndim,i) = rhs_mppde(ist:ien)

! 初期解の設定（時間方向の線形外挿）
  if (nst.gt.2) then

    sol_mppde(ist:ien) = sol_mppde_old(ist:ien) + &
    theta_w*(sol_mppde_old(ist:ien) - sol_mppde_old2(ist:ien))
  
  elseif (nst.eq.2) then
  
    sol_mppde(ist:ien) = sol_mppde_old(ist:ien)
  
  else
  
    sol_mppde(ist:ien) = 0.d0
  
  endif

  return
end subroutine assemble_mppde_particle

subroutine finalize_mppde_solver()
  if (stats_open) close(50)
  stats_open = .false.
  call destroy_particle_solver(mppde_petsc)
end subroutine finalize_mppde_solver

end module mod_sph_calc_ale_vel
