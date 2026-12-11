! Taylor–Green渦の解析誤差評価

module mod_sph_measure_TGV
  implicit none
contains

subroutine measure_TGV(nst)

  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: nst

  integer :: i, nnp_f
  character(len=35) :: csvname
  integer(4), parameter :: fp = 999

  real(8) :: L2_norm_v
  real(8) :: L2_norm_p

  real(8) :: sum_v_error2
  real(8) :: sum_v_exact2

  real(8) :: sum_p_error2
  real(8) :: sum_p_exact2

  real(8) :: e_v(ndim)
  real(8) :: e_p

  real(8) :: v_exact(ndim)
  real(8) :: p_exact

  real(8) :: x, y, k
  real(8) :: x_p, y_p
  real(8) :: t_real

  real(8) :: mean_p_error
  real(8) :: mean_p_exact

  real(8), allocatable :: p_error(:)
  real(8), allocatable :: p_exact_ary(:)

  ! ============================================================
  ! 作業配列の確保
  ! ============================================================
  allocate(p_error(n_particle))
  allocate(p_exact_ary(n_particle))

  ! ============================================================
  ! 物理時刻
  ! ============================================================
  t_real = dt*dble(nst)

  ! ============================================================
  ! 出力ファイル
  ! ============================================================
  csvname = './TGV_csv/csv_error.csv'

  if (nst == 0) then
    open(fp,file=csvname,status='replace')
    write(fp,20) "t","L2_v","L2_p"
    close(fp)
  endif

20 format(A, ',', A, ',', A)

  ! ============================================================
  ! 初期化
  ! ============================================================
  nnp_f = 0

  L2_norm_v = 0.d0
  L2_norm_p = 0.d0

  sum_v_error2 = 0.d0
  sum_v_exact2 = 0.d0

  sum_p_error2 = 0.d0
  sum_p_exact2 = 0.d0

  mean_p_error = 0.d0
  mean_p_exact = 0.d0

  p_error(:) = 0.d0
  p_exact_ary(:) = 0.d0

  k = pi/100.d0

  ! ============================================================
  ! 第1ループ

  ! 1. 厳密解
  ! 2. 速度誤差
  ! 3. 圧力誤差
  ! 4. 圧力誤差の平均
  ! 5. 厳密解のノルム
  ! ============================================================
  do i = 1, n_particle

    if (mpn(i).eq.MPN_BOX) cycle

    nnp_f = nnp_f + 1

    x = xyz_phys(1,i)
    y = xyz_phys(2,i)

    x_p = xyz_phys(1,i) - vel_ale(1,i)*dt
    y_p = xyz_phys(2,i) - vel_ale(2,i)*dt

    ! ----------------------------------------------------------
    ! 速度の厳密解
    ! ----------------------------------------------------------
    v_exact(1) =  v_TGV                                              &
                * dsin(k*x)                                          &
                * dcos(k*y)                                          &
                * dexp(-2.d0*fnu(i)*k**2*t_real)

    v_exact(2) = -v_TGV                                              &
                * dcos(k*x)                                          &
                * dsin(k*y)                                          &
                * dexp(-2.d0*fnu(i)*k**2*t_real)

    ! ----------------------------------------------------------
    ! 圧力の厳密解
    ! ----------------------------------------------------------
    p_exact = 0.25d0*rho(i)*v_TGV**2                                &
            * ( dcos(2.d0*k*x_p) + dcos(2.d0*k*y_p) )                  &
            * dexp(-4.d0*fnu(i)*k**2*t_real)

    ! ----------------------------------------------------------
    ! 速度誤差
    ! ----------------------------------------------------------
    e_v(:) = vel(1:ndim,i) - v_exact(:)

    sum_v_error2 = sum_v_error2 + dot_product(e_v,e_v)

    sum_v_exact2 = sum_v_exact2 + dot_product(v_exact,v_exact)

    ! ----------------------------------------------------------
    ! 圧力誤差
    ! ----------------------------------------------------------
    e_p = p(i) - p_exact

    p_error(i) = e_p
    p_exact_ary(i) = p_exact

    mean_p_error = mean_p_error + e_p
    mean_p_exact = mean_p_exact + p_exact

  enddo

  ! ============================================================
  ! 平均値
  ! ============================================================
  if (nnp_f > 0) then

    mean_p_error = mean_p_error / dble(nnp_f)

    mean_p_exact = mean_p_exact / dble(nnp_f)

  else

    mean_p_error = 0.d0
    mean_p_exact = 0.d0

  endif

  ! ============================================================
  ! 圧力の相対L2誤差

  ! 圧力の任意定数成分を除去：

  ! e_p' = (p - p_exact) - mean(p - p_exact)

  ! 数値圧力を補正:

  ! p <- p - mean(p - p_exact)

  ! ============================================================
  do i = 1, n_particle

    if (mpn(i).eq.MPN_BOX) cycle

    e_p = p_error(i) - mean_p_error

    ! 数値圧力を補正
    p(i) = p(i) - mean_p_error

    sum_p_error2 = sum_p_error2 + e_p**2

    sum_p_exact2 = sum_p_exact2                         &
                 + (p_exact_ary(i) - mean_p_exact)**2

  enddo

  ! ============================================================
  ! 相対L2誤差

  ! 速度：

  ! sqrt(sum(|v-v_exact|^2)/sum(|v_exact|^2))

  ! 圧力：

  ! sqrt(sum(|e_p-mean(e_p)|^2)/
  ! sum(|p_exact-mean(p_exact)|^2))

  ! ============================================================
  if (sum_v_exact2 > 0.d0) then

    L2_norm_v = dsqrt(sum_v_error2 / sum_v_exact2)

  else

    L2_norm_v = 0.d0

  endif

  if (sum_p_exact2 > 0.d0) then

    L2_norm_p = dsqrt(sum_p_error2 / sum_p_exact2)

  else

    L2_norm_p = 0.d0

  endif

  ! ============================================================
  ! 出力
  ! ============================================================
  if (nst.gt.0) then

    open(fp,file=csvname,status='old',position='append')

    write(fp,30) t_real, L2_norm_v, L2_norm_p

    close(fp)

  endif

30 format(ES24.16, ',', ES24.16, ',', ES24.16)

  ! ============================================================
  ! 作業配列の解放
  ! ============================================================
  deallocate(p_error)
  deallocate(p_exact_ary)

end subroutine measure_TGV

end module mod_sph_measure_TGV
