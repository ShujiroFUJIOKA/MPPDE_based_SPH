module mod_sph_set_tau_vms
  implicit none
  
  private
  public :: set_tau_vms
  contains

subroutine set_tau_vms
  use glb_ary
  use glb_scr
  use mpn_code

  implicit none
  integer :: i
  real(8),parameter :: tau_dyn = 1.d0
  real(8),parameter :: c_1 = 4.d0
  real(8),parameter :: c_2 = 2.d0
  real(8) :: hl
  real(8) :: tau_1_tmp
  real(8) :: v_rel_norm

!$OMP parallel default(none) &
!$OMP shared(n_particle,ndim) &
!$OMP shared(rho,fnu,vel_ale,vel) &
!$OMP shared(dt,dx,spacing_eq_ratio) &
!$OMP shared(tau_1,tau_2) &
!$OMP private(i,hl,tau_1_tmp,v_rel_norm)
!$OMP do
  do i = 1, n_particle 
    hl = spacing_eq_ratio(i)*dx
    v_rel_norm = norm2(vel(1:ndim,i)-vel_ale(1:ndim,i))
    tau_1_tmp = 1.d0/(rho(i)*(tau_dyn/dt+ c_2*v_rel_norm/hl + c_1*fnu(i)/hl**2))
    tau_1(i) = tau_1_tmp
    tau_2(i) = hl**2/(c_1*tau_1_tmp)
  enddo 
!$OMP end do
!$OMP end parallel

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn) &
!$OMP private(i)
!$OMP do
  do i = 1, n_particle 
    if(mpn(i).eq.MPN_FLUID)cycle
    call set_min_particle(i)
  enddo 
!$OMP end do
!$OMP end parallel


end subroutine set_tau_vms

subroutine set_min_particle(i)
  use glb_ary
  use glb_scr
  use mpn_code

  implicit none
  integer, intent(in) :: i
  integer :: j,k,k_min
  real(8) :: hl, hl_min
  real(8) :: dhl(ndim)
  real(8) :: xyz_i_phys(ndim)

  min_id(i) = 0
  k_min = 0
  hl_min=huge(1.d0)

  xyz_i_phys(:) = xyz_phys(1:ndim,i)
  do j = 1,numt(i)
    k=kpart(j,i)

    dhl = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    hl  = norm2(dhl)
    if(hl.lt.hl_min)then
      k_min  = k
      hl_min = hl
    endif
  enddo
  if(k_min.ne.0) min_id(i) = k_min

end subroutine set_min_particle

end module
