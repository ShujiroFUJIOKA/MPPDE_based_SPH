! 後方ステップの初期座標変換
module mod_sph_ct_define_bstep
  implicit none

  private
  public :: ct_define_bstep
contains

subroutine ct_define_bstep

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer :: i, j

  ! =========================================================
  ! 後方ステップ流れ
  ! =========================================================
  real(8) :: u

  do i = 1, n_particle
    ! =========================================================
    ! xi -> x
    ! 0 <= xi <= 3000
    ! 3000 < xi < 3500
    ! 滑らかな拡大
    ! 3500 <= xi <= 4000
    ! 一定倍率の拡大
    ! =========================================================
    if(xyz_comp(1,i) <= 1500.0d0)then
      xyz_phys(1,i) = xyz_comp(1,i)
    elseif(xyz_comp(1,i) < 1750.0d0)then
      u = (xyz_comp(1,i)-1500.0d0)/250.0d0
      xyz_phys(1,i) = 1500.0d0 + 250.0d0 * (u + (11.0d0/3.0d0-1.0d0)*smoothstep_integral_01(u))
    else
      xyz_phys(1,i) = 3000.0d0 + (11.0d0/3.0d0)*(xyz_comp(1,i)-2000.0d0)
    endif
    ! =========================================================
    ! y,z方向は座標変換なし
    ! =========================================================
    do j = 2, ndim
      xyz_phys(j,i) = xyz_comp(j,i)
    enddo
  enddo

contains

  ! =========================================================
  ! smoothstepの0からuまでの積分

  ! 積分：int S(v) dv

  ! = u^3 - 0.5 u^4
  ! =========================================================

  real(8) function smoothstep_integral_01(u)

    implicit none

    real(8), intent(in) :: u

    smoothstep_integral_01 = &
      u**3 &
      - 0.5d0*u**4

  end function smoothstep_integral_01

end subroutine ct_define_bstep

end module mod_sph_ct_define_bstep
