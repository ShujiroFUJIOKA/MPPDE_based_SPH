! 中間速度の計算
module mod_sph_predictor
  implicit none
  private
  public :: predictor
contains
subroutine predictor(nst)
  use glb_ary, only: vel, vel_star, acc_visc, acc_body
  use glb_scr, only: n_particle, ndim, dt
  implicit none
  integer, intent(in) :: nst
  integer :: i

!$OMP parallel default(none)  &
!$OMP shared(n_particle) &
!$OMP shared(vel,acc_body,acc_visc) &
!$OMP shared(dt,vel_star,ndim) &
!$OMP private(i)

!$OMP do 
  do i = 1, n_particle

    vel_star(1:ndim,i) = vel(1:ndim,i) +  ( acc_visc(1:ndim,i) + acc_body(1:ndim,i) )*dt 

  end do
!$OMP end do 
!$OMP end parallel 

end subroutine predictor
end module mod_sph_predictor
