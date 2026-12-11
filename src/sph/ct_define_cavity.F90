! キャビティ流れの初期座標変換
module mod_sph_ct_define_cavity
  implicit none

  private
  public :: ct_define_cavity
contains

subroutine ct_define_cavity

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
  ! キャビティ流れ
  ! =========================================================

  real(8) :: L = 100.0d0

  ! Gaussian関数の中心
  real(8) :: x_center = 50.0d0

  ! Gaussian関数の幅
  real(8) :: sigma = 20.0d0

  ! 傾きを指定したい位置 [0,L]
  real(8) :: x_slope = 50.0d0

  ! 指定位置における物理座標と計算座標の微分比
  real(8) :: slope_target = 1.5d0

  real(8) :: A, C
  real(8) :: I0, phi_s

  I0 = gaussian_integral_0L( &
    x_center, &
    sigma &
  )

  phi_s = dexp( &
    -0.5d0 * &
    ((x_slope-x_center)/sigma)**2 &
  )

  A = &
    (slope_target-1.0d0) &
    / &
    (phi_s-slope_target*I0/L)

  if(1.0d0+A < 1.0d-10)then

    write(*,*) &
      'ERROR in ct_define: mapping is not monotone.'

    write(*,*) &
      '1 + A = ', 1.0d0+A

    stop

  endif

  C = &
    L / &
    (L+A*I0)

!$OMP parallel default(none) &
!$OMP shared( &
!$OMP xyz_comp, xyz_phys, n_particle,  &
!$OMP A, C, x_center, sigma, &
!$OMP pi,ndim) &
!$OMP private(i, j)

!$OMP do

  do i = 1, n_particle
    do j = 1, ndim
      xyz_phys(j,i) = xyz_comp(j,i) - 25.d0/acos(-1.d0)*sin(2.d0*acos(-1.d0)*xyz_comp(j,i)/100.d0)
    enddo
  enddo

!$OMP enddo
!$OMP end parallel

contains

  ! =========================================================
  ! CAVITY 補助関数
  ! =========================================================

  real(8) function map_coord_gaussian( &
    x, A, C, xc, sig &
  )

    implicit none

    real(8), intent(in) :: x
    real(8), intent(in) :: A
    real(8), intent(in) :: C
    real(8), intent(in) :: xc
    real(8), intent(in) :: sig

    map_coord_gaussian = &
      C * &
      ( &
        x &
        + A*gaussian_integral_0x( &
          x, xc, sig &
        ) &
      )

  end function map_coord_gaussian

  real(8) function slope_gaussian( &
    x, A, C, xc, sig &
  )

    implicit none

    real(8), intent(in) :: x
    real(8), intent(in) :: A
    real(8), intent(in) :: C
    real(8), intent(in) :: xc
    real(8), intent(in) :: sig

    slope_gaussian = &
      C * &
      ( &
        1.0d0 &
        + A*dexp( &
          -0.5d0*((x-xc)/sig)**2 &
        ) &
      )

  end function slope_gaussian

  real(8) function gaussian_integral_0x( &
    x, xc, sig &
  )

    implicit none

    real(8), intent(in) :: x
    real(8), intent(in) :: xc
    real(8), intent(in) :: sig

    gaussian_integral_0x = &
      sig*dsqrt(0.5d0*pi) * &
      ( &
        derf( &
          (x-xc)/(dsqrt(2.0d0)*sig) &
        ) &
        - &
        derf( &
          (0.0d0-xc)/(dsqrt(2.0d0)*sig) &
        ) &
      )

  end function gaussian_integral_0x

  real(8) function gaussian_integral_0L( &
    xc, sig &
  )

    implicit none

    real(8), intent(in) :: xc
    real(8), intent(in) :: sig

    gaussian_integral_0L = &
      sig*dsqrt(0.5d0*pi) * &
      ( &
        derf( &
          (L-xc)/(dsqrt(2.0d0)*sig) &
        ) &
        - &
        derf( &
          (0.0d0-xc)/(dsqrt(2.0d0)*sig) &
        ) &
      )

  end function gaussian_integral_0L

end subroutine ct_define_cavity

end module mod_sph_ct_define_cavity
