! 円柱周り流れの初期座標変換
module mod_sph_ct_define_karman
  implicit none

  private
  public :: ct_define_karman
contains

  ! --------------------------------------------------
  ! 3次エルミート補間ヘルパー関数
  ! --------------------------------------------------
  pure function cubic_hermite(t, p0, p1, m0, m1) result(res)
    real(8), intent(in) :: t, p0, p1, m0, m1
    real(8) :: res, t2, t3, h00, h10, h01, h11

    t2 = t**2
    t3 = t**3
    h00 =  2.0d0*t3 - 3.0d0*t2 + 1.0d0
    h10 =        t3 - 2.0d0*t2 + t
    h01 = -2.0d0*t3 + 3.0d0*t2
    h11 =        t3 -       t2

    res = h00*p0 + h10*m0 + h01*p1 + h11*m1
  end function cubic_hermite

  ! --------------------------------------------------
  ! x方向の座標変換 (xi -> x)
  ! D_diameter を基準にスケールを連動させる
  ! --------------------------------------------------
  pure function transform_x(xi, L_left, D_dia) result(x)
    real(8), intent(in) :: xi, L_left, D_dia
    real(8) :: x, t
    real(8) :: dL_left, dL_right
    real(8) :: slope_left_end, slope_right_end
    real(8) :: xi_c1, x_c1, xi_c2, x_c2, L_right
    real(8), parameter :: slope_center = 0.5d0  ! 解像度2倍 (dx/dxi = 0.5)

    ! D_diameter に応じて中央領域や右端をスケーリング
    x_c1    = -5.0d0  * D_dia
    xi_c1   = x_c1    / slope_center  ! -10.0d0 * D_dia
    x_c2    =  10.0d0  * D_dia  ! 中心に対称な領域の右端
    xi_c2   = x_c2    / slope_center
    L_right = 50.0d0  * D_dia

    if (xi < xi_c1) then
      dL_left = xi_c1 - L_left
      t = (xi - L_left) / dL_left
      slope_left_end = (x_c1 - L_left) / dL_left
      x = cubic_hermite(t, L_left, x_c1, slope_left_end * dL_left, slope_center * dL_left)
    else if (xi <= xi_c2) then
      x = slope_center * xi
    else
      dL_right = L_right - xi_c2
      t = (xi - xi_c2) / dL_right
      slope_right_end = (L_right - x_c2) / dL_right
      x = cubic_hermite(t, x_c2, L_right, slope_center * dL_right, slope_right_end * dL_right)
    end if
  end function transform_x

  ! --------------------------------------------------
  ! y方向の座標変換 (eta -> y)
  ! --------------------------------------------------
  pure function transform_y(eta, L_y, D_dia) result(y)
    real(8), intent(in) :: eta, L_y, D_dia
    real(8) :: y, t
    real(8) :: eta_c1, y_c1, eta_c2, y_c2
    real(8) :: d_len, slope_end
    real(8), parameter :: slope_center = 0.5d0

    y_c1   = -5.0d0 * D_dia
    eta_c1 = y_c1 / slope_center 
    y_c2   =  5.0d0 * D_dia
    eta_c2 = y_c2 / slope_center 

    if (eta < eta_c1) then
      d_len = eta_c1 - (-L_y)
      t = (eta - (-L_y)) / d_len
      slope_end = (y_c1 - (-L_y)) / d_len
      y = cubic_hermite(t, -L_y, y_c1, slope_end * d_len, slope_center * d_len)
    else if (eta <= eta_c2) then
      y = slope_center * eta
    else
      d_len = L_y - eta_c2
      t = (eta - eta_c2) / d_len
      slope_end = (L_y - y_c2) / d_len
      y = cubic_hermite(t, y_c2, L_y, slope_center * d_len, slope_end * d_len)
    end if
  end function transform_y

  ! --------------------------------------------------
  ! 座標変換のメイン処理
  ! --------------------------------------------------
  subroutine ct_define_karman

    use mpn_code
    use glb_ary
    use glb_scr
    use glb_fio
    use glb_ary_fj
    use matmul_module
    use lssph_kernels

    implicit none

    integer :: i
    real(8) :: x_left_limit, y_limit

    ! パターンに応じた制限値の切り替え
    if (pattern_karman == 1) then
      x_left_limit = -20.0d0 * D_diameter
      y_limit      =  20.0d0 * D_diameter
    else
      x_left_limit = -40.0d0 * D_diameter
      y_limit      =  40.0d0 * D_diameter
    end if

    do i = 1, n_particle
      ! x方向の変換に円柱直径を使用する．
      xyz_phys(1,i) = transform_x(xyz_comp(1,i), x_left_limit, D_diameter)

      ! y方向の変換に円柱直径を使用する．
      xyz_phys(2,i) = transform_y(xyz_comp(2,i), y_limit, D_diameter)
    end do

  end subroutine ct_define_karman

end module mod_sph_ct_define_karman
