! ALE粒子の物理座標更新
module mod_sph_particle_position
  implicit none
  private
  public :: update_particle_position
contains
subroutine update_particle_position
  use glb_ary, only: xyz_phys, vel_ale
  use glb_scr, only: frame_type, FRAME_ALE, n_particle, ndim, dt
  implicit none
  integer :: i

if(frame_type == FRAME_ALE)then
!$OMP parallel default(none)  &
!$OMP shared(n_particle,xyz_phys,vel_ale,dt,ndim) &
!$OMP private(i) 
!$OMP do
  do i = 1, n_particle
    xyz_phys(1:ndim,i) = xyz_phys(1:ndim,i) + vel_ale(1:ndim,i)*dt
  enddo
!$OMP end do
!$OMP end parallel
endif

return

end subroutine update_particle_position
end module mod_sph_particle_position
