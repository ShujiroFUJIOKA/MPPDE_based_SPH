! 圧力・移流項による速度修正
module mod_sph_corrector
  implicit none
  private
  public :: corrector
contains
subroutine corrector(nst)
  use mpn_code, only: MPN_BOX
  use glb_ary, only: mpn, vel, vel_star, acc_pres, acc_advec
  use glb_scr, only: n_particle, ndim, dt, output_interval
  use mod_sph_output, only: make_vtk_binary, make_vtk_binary_glb
  implicit none
  integer, intent(in) :: nst
  integer :: i, flg_stop

  flg_stop = 0
!$OMP parallel default(none) &
!$OMP shared(mpn,n_particle,dt,vel,vel_star,acc_pres,acc_advec,ndim) &
!$OMP reduction(max:flg_stop) &
!$OMP private(i)
!$OMP do
  do i = 1, n_particle
    if(mpn(i).le.MPN_BOX) cycle
    vel(1:ndim,i) = vel_star(1:ndim,i) + (acc_pres(1:ndim,i)+acc_advec(1:ndim,i))*dt
    if (any(vel(:,i) .ne. vel(:,i))) flg_stop = 1
  enddo
!$OMP end do
!$OMP end parallel

  if(flg_stop.eq.1) then
    call make_vtk_binary(nst+output_interval)
    call make_vtk_binary_glb(nst+output_interval)
    stop
  endif

end subroutine corrector
end module mod_sph_corrector
