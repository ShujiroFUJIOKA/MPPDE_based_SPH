! ALE粒子移動速度の全体制限
module mod_sph_lim_ale_vel
  implicit none
  private
  public :: lim_ale_vel

contains

subroutine lim_ale_vel
  use mpn_code, only: MPN_FLUID
  use glb_ary, only: mpn, vel_ale, ale_limit_factor, spacing_min_ratio
  use glb_scr, only: n_particle, dt, dx, ndim, moving_monitor

  implicit none
  integer :: i
  real(8) :: vel_mag, lim_vel
  real(8) :: coef_min, coef

  ale_limit_factor(:) = 1.d0

  ! 各流体粒子の移動速度から制限係数を計算する．
!$OMP parallel default(none) &
!$OMP shared(mpn,n_particle,vel_ale) &
!$OMP shared(ale_limit_factor,dt,dx,ndim) &
!$OMP shared(spacing_min_ratio,moving_monitor) &
!$OMP private(i,vel_mag,lim_vel,coef)
!$OMP do
  do i = 1, n_particle
    if(mpn(i).ne.MPN_FLUID)cycle

    vel_mag = norm2(vel_ale(1:ndim,i))

    if(.not.moving_monitor)then
      lim_vel = 0.1d0*spacing_min_ratio(i)*dx/dt
    else
      lim_vel = 100.d0
    endif

    coef = 1.d0
    if(vel_mag.gt.lim_vel)then
      coef = lim_vel/vel_mag
    endif
    ale_limit_factor(i) = coef
  enddo
!$OMP end do
!$OMP end parallel

  ! 全粒子に共通の最小制限係数を適用する．
  coef_min = minval(ale_limit_factor)

!$OMP parallel default(none) &
!$OMP shared(n_particle,vel_ale,coef_min,ndim) &
!$OMP private(i)
!$OMP do
  do i = 1, n_particle
    vel_ale(1:ndim,i) = coef_min*vel_ale(1:ndim,i)
  enddo
!$OMP end do
!$OMP end parallel

end subroutine lim_ale_vel

end module mod_sph_lim_ale_vel
