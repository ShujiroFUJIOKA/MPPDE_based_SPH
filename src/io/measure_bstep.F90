! 後方ステップ流れの計測
module mod_sph_measure_bstep
  implicit none
contains
subroutine measure_bstep(nst)

  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: nst

  integer, parameter :: nref_x = 2
  integer, parameter :: nref_y = 21
  real(8), parameter :: dx_measure = 0.1d0

  ! 定量比較用の参照座標．
  ! 区間[0,1]の無次元座標．
  real(8), parameter :: xref(nref_x) = (/700.d0,1500.d0/) 

  real(8), parameter :: yref(nref_y) = (/ &
       0.50d0,  0.45d0,  0.40d0,  0.35d0,  0.30d0, &
       0.25d0,  0.20d0,  0.15d0,  0.10d0,  0.05d0, &
       0.00d0, -0.05d0, -0.10d0, -0.15d0, -0.20d0, &
      -0.25d0, -0.30d0, -0.35d0, -0.40d0, -0.45d0, &
      -0.50d0 /)

  integer :: nnp_plot, nnp_eval
  integer :: nnp_tx, nnp_ty
  integer :: i, j, n, idx

  character(len=35) :: csvname_x, csvname_y
  integer(4), parameter :: fp_x = 999, fp_y = 998

  real(8), allocatable :: xyz_mx(:,:)
  real(8), allocatable :: xyz_my(:,:)
  real(8), allocatable :: xyz_mtx(:,:)
  real(8), allocatable :: xyz_mty(:,:)
  real(8), allocatable :: vel_tx(:,:)
  real(8), allocatable :: vel_ty(:,:)
  real(8), allocatable :: vel_mx(:,:)
  real(8), allocatable :: vel_my(:,:)

  real(8) :: xyz_i_phys(2), dxyz_phys(2), wij, coef
  real(8) :: vecp  (n_basis+1), matI(n_basis+1,n_basis+1)
  real(8) :: rhs   (2,n_basis+1)
  real(8) :: deriv (2,n_basis+1)
  real(8) :: matM    (n_basis+1,n_basis+1)
  real(8) :: ppT(n_basis+1,n_basis+1)
  real(8) :: ls_op (n_basis+1,n_basis+1)

  real(8) :: norm(2)
  real(8) :: dotn, cosang, wang
  real(8), parameter :: p_ang = 2.0d0

  ! ------------------------------------------------------------------
  ! 2本の中心線付近の粒子を抽出する．
  ! ------------------------------------------------------------------
  allocate(xyz_mtx(2,n_particle))
  allocate(xyz_mty(2,n_particle))
  allocate(vel_tx(2,n_particle))
  allocate(vel_ty(2,n_particle))

  xyz_mtx = 0.d0
  xyz_mty = 0.d0
  vel_tx  = 0.d0
  vel_ty  = 0.d0

  ! ------------------------------------------------------------------
  ! 出力ファイル．
  ! ------------------------------------------------------------------
  write(csvname_x, '(a,I7.7,a)') './bstep_csv/csv_7_', int(nst/output_interval), '.csv'
  open(fp_x, file=csvname_x, status='replace')
  write(fp_x,'(A)') 'kind,y/L,u/U,v/U'

  write(csvname_y, '(a,I7.7,a)') './bstep_csv/csv_15_', int(nst/output_interval), '.csv'
  open(fp_y, file=csvname_y, status='replace')
  write(fp_y,'(A)') 'kind,y/U,u/U,v/U'

  ! ------------------------------------------------------------------
  ! 測定点．

  ! 可視化用測定点：

  ! 誤差評価点：
  ! 上記の固定xref/yref座標（17点）
  ! ------------------------------------------------------------------
  nnp_plot = nint(100.0d0 / dx_measure) + 1
  nnp_eval = nnp_plot + nref_y

  allocate(xyz_mx(2,nnp_eval))
  allocate(xyz_my(2,nnp_eval))
  allocate(vel_mx(2,nnp_eval))
  allocate(vel_my(2,nnp_eval))

  xyz_mx = 0.d0
  xyz_my = 0.d0
  vel_mx = 0.d0
  vel_my = 0.d0

  ! 可視化用の密な測定点．
  do i = 1, nnp_plot
    xyz_mx(1,i) = xref(1)
    xyz_mx(2,i) = dble(i-1) * dx_measure

    xyz_my(1,i) = xref(2)
    xyz_my(2,i) = dble(i-1) * dx_measure
  enddo

  ! 端点座標を厳密に設定する．
  xyz_mx(1,1)        = xref(1)
  xyz_mx(2,nnp_plot) = 100.d0
  xyz_my(1,1)        = xref(2)
  xyz_my(2,nnp_plot) = 100.d0

  ! 中心線上の境界値．
  vel_mx(:,1)        = 0.d0
  vel_mx(:,nnp_plot) = 0.d0
  vel_my(:,1)        = 0.d0
  vel_my(:,nnp_plot) = 0.d0

  ! 定量誤差評価用の固定点．
  do i = 1, nref_y
    idx = nnp_plot + i

    xyz_mx(1,idx) = xref(1)
    xyz_mx(2,idx) = 100.d0*(yref(i) + 0.5d0)

    xyz_my(1,idx) = xref(2)
    xyz_my(2,idx) = 100.d0*(yref(i) + 0.5d0)

    if (yref(i) == -0.5d0) then
      vel_my(:,idx) = 0.d0
    elseif (yref(i) == 0.5d0) then
      vel_my(:,idx) = 0.d0
    endif
  enddo

  ! ------------------------------------------------------------------
  ! 水平・鉛直中心線付近の粒子を抽出する．
  ! ------------------------------------------------------------------
  nnp_tx = 0
  nnp_ty = 0

  do i = 1, n_particle
    if (xyz_phys(1,i) > xref(1) - 5.d0*dx .and. &
        xyz_phys(1,i) < xref(1) + 5.d0*dx) then
      nnp_tx = nnp_tx + 1
      xyz_mtx(:,nnp_tx) = xyz_phys(1:ndim,i)
      vel_tx(:,nnp_tx) = vel(1:ndim,i)
    endif

    if (xyz_phys(1,i) > xref(2) - 5.d0*dx .and. &
        xyz_phys(1,i) < xref(2) + 5.d0*dx) then
      nnp_ty = nnp_ty + 1
      xyz_mty(:,nnp_ty) = xyz_phys(1:ndim,i)
      vel_ty(:,nnp_ty) = vel(1:ndim,i)
    endif
  enddo

  ! ------------------------------------------------------------------
  ! 可視化点と誤差評価点におけるLS補間．
  ! 境界点は直接指定し，補間しない．
  ! ------------------------------------------------------------------
!$OMP parallel default(none) &
!$OMP shared(xyz_mx, xyz_my, nnp_eval, dx) &
!$OMP shared(xyz_mtx, xyz_mty) &
!$OMP shared(nnp_tx, nnp_ty) &
!$OMP shared(fmass, rho,ndim,n_basis) &
!$OMP shared(vel_tx, vel_ty) &
!$OMP shared(vel_mx, vel_my) &
!$OMP private(matI,matM,ls_op,ppT) &
!$OMP private(dxyz_phys,wij,vecp,xyz_i_phys) &
!$OMP private(deriv,rhs,coef) &
!$OMP private(dotn,cosang,wang) &
!$OMP private(i,j,n,norm)
!$OMP do
  do i = 1, nnp_eval

    matI = 0.d0
    do n = 1, n_basis + 1
      matI(n,n) = 1.d0
    enddo

    ! ============ x方向： v(x, y=50) ==========================
    if (xyz_mx(1,i) > xref(1) - 5.d0*dx .and. &
        xyz_mx(1,i) < xref(1) + 5.d0*dx) then
      xyz_i_phys = xyz_mx(:,i)
      matM = 0.d0
      ls_op = 0.d0
      deriv = 0.d0
      rhs = 0.d0

      norm(1) = 1.d0
      norm(2) = 1.d0

      do j = 1, nnp_tx
        dxyz_phys(:) = xyz_mtx(:,j) - xyz_i_phys
        if (norm2(dxyz_phys) < 1.d-2*dx) cycle

        call weight_ls_bstep(dxyz_phys,wij)
        if (wij == 0.d0) cycle

        dotn = dxyz_phys(1)*norm(1) + dxyz_phys(2)*norm(2)
        cosang = dabs(dotn) / (norm2(dxyz_phys)*norm2(norm))
        cosang = max(0.d0, min(1.d0, cosang))
        wang = cosang**p_ang
        coef = wij * wang

        call set_vecp_LS_bstep_vel(dxyz_phys,vecp)
        call tensor_product(vecp,vecp,ppT)

        matM = matM + coef*ppT
        rhs(1,:) = rhs(1,:) + coef*vecp*vel_tx(1,j)
        rhs(2,:) = rhs(2,:) + coef*vecp*vel_tx(2,j)
      enddo

      call calc_ls_operator(n_basis+1, matM, matI, ls_op, 'Cavity vx')
      call matvec_mul(ls_op,rhs(1,:),deriv(1,:))
      call matvec_mul(ls_op,rhs(2,:),deriv(2,:))
      vel_mx(:,i) = deriv(:,1)
    endif

    ! ============ y方向： u(x=50, y) ==========================
    if (xyz_my(1,i) > xref(2) - 5.d0*dx .and. &
        xyz_my(1,i) < xref(2) + 5.d0*dx) then
      xyz_i_phys = xyz_my(:,i)
      matM = 0.d0
      ls_op = 0.d0
      deriv = 0.d0
      rhs = 0.d0

      norm(1) = 1.d0
      norm(2) = 1.d0

      do j = 1, nnp_ty
        dxyz_phys(:) = xyz_mty(:,j) - xyz_i_phys
        if (norm2(dxyz_phys) < 1.d-2*dx) cycle

        call weight_ls_bstep(dxyz_phys,wij)
        if (wij == 0.d0) cycle

        dotn = dxyz_phys(1)*norm(1) + dxyz_phys(2)*norm(2)
        cosang = dabs(dotn) / (norm2(dxyz_phys)*norm2(norm))
        cosang = max(0.d0, min(1.d0, cosang))
        wang = cosang**p_ang
        coef = wij * wang

        call set_vecp_LS_bstep_vel(dxyz_phys,vecp)
        call tensor_product(vecp,vecp,ppT)

        matM = matM + coef*ppT
        rhs(1,:) = rhs(1,:) + coef*vecp*vel_ty(1,j)
        rhs(2,:) = rhs(2,:) + coef*vecp*vel_ty(2,j)
      enddo

      call calc_ls_operator(n_basis+1, matM, matI, ls_op, 'Bstep vy')
      call matvec_mul(ls_op,rhs(1,:),deriv(1,:))
      call matvec_mul(ls_op,rhs(2,:),deriv(2,:))
      vel_my(:,i) = deriv(:,1)
    endif

  enddo
!$OMP end do
!$OMP end parallel

  ! ------------------------------------------------------------------
  ! 両方のデータを同じCSVファイルに出力する．
  ! ------------------------------------------------------------------
  do i = 1, nnp_plot
    write(fp_x,30) 'plot', (xyz_mx(2,i)-50.d0)/100.d0, vel_mx(1,i)/100.d0, vel_mx(2,i)
    write(fp_y,30) 'plot', (xyz_my(2,i)-50.d0)/100.d0, vel_my(1,i)/100.d0, vel_my(2,i)
  enddo

  do i = 1, nref_y
    idx = nnp_plot + i
    write(fp_x,30) 'eval', (xyz_mx(2,idx)-50.d0)/100.d0, vel_mx(1,idx)/100.d0, vel_mx(2,idx)
    write(fp_y,30) 'eval', (xyz_my(2,idx)-50.d0)/100.d0, vel_my(1,idx)/100.d0, vel_my(2,idx)
  enddo

30 format(A, ',', ES24.16, ',', ES24.16, ',', ES24.16)

  close(fp_x)
  close(fp_y)

end subroutine measure_bstep

pure subroutine set_vecp_LS_bstep_vel(dxyz_phys,vecp)
  use glb_scr
  implicit none

  real(8), intent(in)  :: dxyz_phys(2)
  real(8), intent(out) :: vecp(n_basis+1)

  vecp = 0.d0
  vecp(1) = 1.d0
  vecp(2:3) = dxyz_phys
  vecp(4:5) = dxyz_phys*dxyz_phys
  vecp(6) = dxyz_phys(1)*dxyz_phys(2)

end subroutine set_vecp_LS_bstep_vel

subroutine weight_ls_bstep(dxyz_phys, wij)
  use glb_scr
  implicit none

  real(8), intent(in)  :: dxyz_phys(2)
  real(8), intent(out) :: wij

  real(8) :: dist_phys, z
  real(8) :: hh_m
  real(8) :: c1
  real(8), parameter :: alpha_g = 2.0d0
  real(8), parameter :: zcut    = 2.0d0

  wij = 0.0d0

  dist_phys = norm2(dxyz_phys)

  ! LS補間では従来の拡大影響半径を維持する．
  hh_m = 3.0d0 * h_kernel

  z = dist_phys / hh_m
  if (z <= zcut) then
    c1 = alpha_g / (pi * hh_m**2)
    wij = c1 * dexp(-alpha_g * z**2)
  endif

end subroutine weight_ls_bstep

end module mod_sph_measure_bstep
