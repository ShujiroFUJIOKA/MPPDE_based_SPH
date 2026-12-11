! 円柱周り流れの計測
module mod_sph_measure_karman
  implicit none
contains
subroutine measure_karman(nst)

  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: nst
  integer :: nnp_t, n_circle
  integer :: i, j, n
  character(len=35)    :: csvname
  integer(4), parameter :: fp_k = 999
  real(8), parameter   :: dx_circle = 1.d-2
  real(8) :: ds_circle
  real(8), allocatable :: xyz_m(:,:)
  real(8), allocatable :: norm_m(:,:)
  real(8), allocatable :: p_m(:)
  real(8), allocatable :: forc_m(:,:)
  real(8) :: F(2)
  real(8) :: Fp(2),Fv(2)

  real(8), allocatable :: xyz_t(:,:)
  real(8), allocatable :: vel_t(:,:)
  real(8), allocatable :: p_t(:)
  real(8) :: t_real, fnu_tmp, rho_tmp, q

  allocate(xyz_t(2,n_particle))
  allocate(vel_t(2,n_particle))
  allocate(p_t(n_particle))

  t_real = dt*dble(nst)

  xyz_t = 0.d0
  vel_t = 0.d0; p_t = 0.d0
  csvname = './karman_csv/csv_Fdl.csv'
  if (nst == 0) then
    open(fp_k,file=csvname,status='replace')
    write(fp_k,20) "t","CDp","CDv","CD","CLp","CLv","CL"
    close(fp_k)
  endif

  20 format(A, ',', A, ',', A, ',', A, ',', A, ',', A, ',', A)

  nnp_t = 0

  fnu_tmp = 0.d0
  rho_tmp = 0.d0
  do i = 1, n_particle
    if(fnu_tmp.eq.0.d0) fnu_tmp = fnu(i)
    if(rho_tmp.eq.0.d0) rho_tmp = rho(i)
    if(mpn(i).eq.MPN_BOX)cycle
    if(  xyz_phys(2,i)>D_center(2)-D_diameter*(1.d0+dx).and.xyz_phys(2,i)<D_center(2)+D_diameter*(1.d0+dx))then
      if(xyz_phys(1,i)>D_center(1)-D_diameter*(1.d0+dx).and.xyz_phys(1,i)<D_center(1)+D_diameter*(1.d0+dx)) then
        nnp_t = nnp_t + 1
        xyz_t(:,nnp_t) = xyz_phys(1:ndim,i)
        vel_t(:,nnp_t) = vel(1:ndim,i)
        p_t  (  nnp_t) = p(i)
      endif
    endif
  end do

  n_circle = nint(2.d0*pi*0.5d0*D_diameter/dx_circle)
  ds_circle = 2.d0*pi*0.5d0*D_diameter/dble(n_circle)
  allocate(xyz_m(2,n_circle))
  allocate(norm_m(2,n_circle))
  allocate(p_m(n_circle))
  allocate(forc_m(2,n_circle))

!$OMP parallel default(none) & 
!$OMP shared(n_circle,xyz_m,pi,norm_m,D_center,D_diameter) & 
!$OMP private(i)
!$OMP do
  do i = 1, n_circle
    xyz_m(1,i) = D_center(1) + 0.5d0*D_diameter * dcos(2.0d0 * pi * dble(i-1) / dble(n_circle))
    xyz_m(2,i) = D_center(2) + 0.5d0*D_diameter * dsin(2.0d0 * pi * dble(i-1) / dble(n_circle))
    norm_m(1,i)=(xyz_m(1,i) - D_center(1))/(0.5d0*D_diameter)
    norm_m(2,i)=(xyz_m(2,i) - D_center(2))/(0.5d0*D_diameter)
  enddo
!$OMP enddo
!$OMP end parallel

!$OMP parallel default(none) & 
!$OMP shared(n_circle,fnu_tmp,forc_m) & 
!$OMP shared(xyz_t,xyz_m,norm_m) & 
!$OMP shared(p_t,vel_t,p_m,nnp_t) & 
!$OMP private(i)
!$OMP do
  do i = 1, n_circle
    call measure_karman_p  (i,xyz_t,  p_t,xyz_m(:,i),   p_m(  i),norm_m(:,i),nnp_t)
    call measure_karman_vel(i,xyz_t,vel_t,xyz_m(:,i),forc_m(:,i),norm_m(:,i),nnp_t)
    forc_m(:,i) = fnu_tmp*forc_m(:,i)
  enddo
!$OMP enddo
!$OMP end parallel

  F = 0.d0
  Fp = 0.d0
  Fv = 0.d0
  do i = 1, n_circle
    Fp(:) = Fp(:) - p_m(i)*ds_circle*norm_m(:,i)
    Fv(:) = Fv(:) + forc_m(:,i)*rho_tmp*ds_circle
  enddo

  q = 0.5d0*rho_tmp*v_karman**2*D_diameter
  Fp(:) = Fp(:)/q
  Fv(:) = Fv(:)/q
  F (:) = Fp(:) + Fv(:)
  if(nst.gt.0)then
    open(fp_k,file=csvname,status='old',position='append')
    write(fp_k,30) t_real*v_karman/D_diameter,Fp(1),Fv(1),F(1),Fp(2),Fv(2),F(2)
    close(fp_k)
  endif

  30 format(ES24.16, ',', ES24.16, ',', ES24.16, ',', ES24.16, ',', ES24.16, ',', ES24.16, ',', ES24.16)

  deallocate(xyz_t,vel_t,p_t)
  deallocate(xyz_m,norm_m,p_m,forc_m)

end subroutine measure_karman

subroutine measure_karman_p(i,xyz_t,p_t,xyz_i_phys,p_m,norm,nnp_t)
  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i,nnp_t
  real(8), intent(in) :: xyz_t(2,*), p_t(*)
  real(8), intent(in) :: xyz_i_phys(2), norm(2)
  real(8), intent(out) :: p_m
  integer :: j, n
  real(8) :: dxyz_phys(2)
  real(8) :: wij, coef
  real(8) :: dotn,cosang,wang
  real(8), parameter :: p_ang = 2.0d0

  real(8) :: vecp  (n_basis+1)
  real(8) :: deriv (n_basis+1)
  real(8) :: tmp   (n_basis+1)
  real(8) :: matI  (n_basis+1,n_basis+1)
  real(8) :: matM    (n_basis+1,n_basis+1)
  real(8) :: ls_op (n_basis+1,n_basis+1)
  real(8) :: ppT(n_basis+1,n_basis+1)

  tmp   = 0.d0
  matM    = 0.d0
  ls_op = 0.d0
  matI  = 0.d0
  do n = 1, n_basis + 1
    matI(n,n) = 1.d0
  enddo
  do j = 1, nnp_t
    dxyz_phys(:) = xyz_t(:,j) - xyz_i_phys(:)
    call weight_ls_karman(dxyz_phys,wij)
    if(wij.eq.0.d0) cycle
    dotn = dxyz_phys(1)*norm(1) + dxyz_phys(2)*norm(2)
    if(norm2(dxyz_phys).lt.1.d-10)cycle
    cosang = dabs(dotn) / (norm2(dxyz_phys)*norm2(norm))
    cosang = max(0.d0, min(1.d0, cosang))
    wang = cosang**p_ang
    coef = wij

    call set_vecp_LS_karman_p(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)

    tmp = tmp + coef*vecp*p_t(j)
    matM  = matM  + coef*ppT

  enddo

  call calc_ls_operator(n_basis+1,matM,matI,ls_op,'KARMAN P')
  call matvec_mul(ls_op,tmp,deriv)
  p_m = deriv(1)

end subroutine measure_karman_p

subroutine measure_karman_vel(i,xyz_t,vel_t,xyz_i_phys,forc_m,norm,nnp_t)
  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i,nnp_t
  real(8), intent(in) :: xyz_t(2,*), vel_t(2,*)
  real(8), intent(in) :: xyz_i_phys(2), norm(2)
  real(8), intent(out) :: forc_m(2)
  integer :: j, n
  real(8) :: dxyz_phys(2)
  real(8) :: wij, coef
  real(8) :: dotn,cosang,wang
  real(8), parameter :: p_ang = 2.0d0

  real(8) :: vecp  (n_basis)
  real(8) :: deriv (2,n_basis)
  real(8) :: tmp   (2,n_basis)
  real(8) :: matI  (n_basis,n_basis)
  real(8) :: matM    (n_basis,n_basis)
  real(8) :: ls_op (n_basis,n_basis)
  real(8) :: ppT(n_basis,n_basis)
  real(8) :: dudx, dudy, dvdx, dvdy

  tmp   = 0.d0
  matM    = 0.d0
  ls_op = 0.d0
  matI  = 0.d0
  do n = 1, n_basis
    matI(n,n) = 1.d0
  enddo
  do j = 1, nnp_t
    dxyz_phys(:) = xyz_t(:,j) - xyz_i_phys(:)
    call weight_ls_karman(dxyz_phys,wij)
    if(wij.eq.0.d0) cycle
    dotn = dxyz_phys(1)*norm(1) + dxyz_phys(2)*norm(2)
    if(norm2(dxyz_phys).lt.1.d-10)cycle
    cosang = dabs(dotn) / (norm2(dxyz_phys)*norm2(norm))
    cosang = max(0.d0, min(1.d0, cosang))
    wang = cosang**p_ang
    coef = wij
    call set_vecp_LS_karman_vel(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)
    
    do n = 1,2
      tmp(n,:) = tmp(n,:) + coef*vecp(:)*vel_t(n,j)
    enddo
    matM  = matM  + coef*ppT
  enddo

  call calc_ls_operator(n_basis,matM,matI,ls_op,'KARMAN V')
  do n = 1,2
    call matvec_mul(ls_op,tmp(n,:),deriv(n,:))
  enddo
  dudx = deriv(1,1)
  dudy = deriv(1,2)
  dvdx = deriv(2,1)
  dvdy = deriv(2,2)
  forc_m(1) = 2.d0*dudx*norm(1) + (dudy + dvdx)*norm(2)
  forc_m(2) = (dudy + dvdx)*norm(1) + 2.d0*dvdy*norm(2)
end subroutine measure_karman_vel

pure subroutine set_vecp_LS_karman_p(dxyz_phys,vecp)
  use glb_scr
  real(8), intent(in)  :: dxyz_phys(2)
  real(8), intent(out) :: vecp(n_basis+1)

  vecp = 0.d0
  vecp(1) = 1.d0
  vecp(2:3) = dxyz_phys
  vecp(4:5) = dxyz_phys*dxyz_phys
  vecp(6) = dxyz_phys(1)*dxyz_phys(2)

end subroutine set_vecp_LS_karman_p

pure subroutine set_vecp_LS_karman_vel(dxyz_phys,vecp)
  use glb_scr
  real(8), intent(in)  :: dxyz_phys(2)
  real(8), intent(out) :: vecp(n_basis)

  vecp = 0.d0
  vecp(1:2) = dxyz_phys
  vecp(3:4) = dxyz_phys*dxyz_phys
  vecp(5) = dxyz_phys(1)*dxyz_phys(2)

end subroutine set_vecp_LS_karman_vel

subroutine weight_ls_karman(dxyz_phys, wij)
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

  ! 影響半径を広げる
  if(frame_type == FRAME_ALE .and. PCT)then
    hh_m = 1.0d0 * h_kernel
  else
    hh_m = 2.0d0 * h_kernel
  endif

  z = dist_phys / hh_m
  if (z <= zcut) then
    c1 = alpha_g / (pi * hh_m**2)
    wij = c1 * dexp(-alpha_g * z**2)
  endif

end subroutine weight_ls_karman

end module mod_sph_measure_karman
