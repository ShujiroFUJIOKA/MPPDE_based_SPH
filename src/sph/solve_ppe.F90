module mod_sph_solve_ppe

  implicit none

contains
subroutine solve_ppe(nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use mod_sph_output
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: nst
  integer :: i, iter, flg_stop
  character(len=16) :: ppe_sel

  ! 時間外挿係数
  real(8), parameter :: theta_p = 1.d0

  flg_stop = 0

  ! ======================================================
  ! 時間外挿による圧力の初期解の設定
  ! ======================================================
  if (nst.gt.2) then

    !$OMP parallel do default(none) &
    !$OMP shared(n_particle,p,p_old,p_old2,ppe_row_type) &
    !$OMP private(i)
    do i = 1,n_particle

      ! PPEの求解対象粒子のみ時間外挿を適用
      if (ppe_row_type(i).eq.NPRES_ACTIVE) then

        p(i) = p_old(i) &
             + theta_p*(p_old(i)-p_old2(i))

      endif

    enddo
    !$OMP end parallel do

  endif

  ! ======================================================
  ! 圧力Poisson方程式の求解
  ! ======================================================
  ! 環境変数 PPE_SOLVER=own のとき自作BiCGSTAB+幾何的MG，それ以外はPETSc
  call get_environment_variable('PPE_SOLVER', ppe_sel)
  if (trim(ppe_sel) == 'own') then
    call solve_poisson_own( &
        n_particle, n_particle, max_neighbor, &
        rhs_ppe, p, mat_coef, numt, kpart, &
        ppe_row_type, iter, num_iter, nst)
  else
    call solve_poisson_particle( &
        n_particle, n_particle, max_neighbor, n_particle, &
        rhs_ppe, p, mat_coef, numt, kpart, &
        ppe_row_type, gid, iter, num_iter, nst)
  end if

  ! ======================================================
  ! 圧力の異常値（NaN）の検査
  ! ======================================================
  !$OMP parallel do default(none) &
  !$OMP shared(n_particle,p) &
  !$OMP reduction(max:flg_stop) &
  !$OMP private(i)
  do i = 1,n_particle

    if (p(i).ne.p(i)) then
      flg_stop = 1
    endif

  enddo
  !$OMP end parallel do

  ! 異常値が検出された場合は計算結果を出力して停止
  if (flg_stop.eq.1) then

    call make_vtk_binary(nst+output_interval)
    call make_vtk_binary_glb(nst+output_interval)
    stop

  endif

  ! ======================================================
  ! 圧力の履歴の更新
  ! ======================================================
  !$OMP parallel do default(none) &
  !$OMP shared(n_particle,p,p_old,p_old2) &
  !$OMP private(i)
  do i = 1,n_particle

    ! 前ステップの圧力を2ステップ前の圧力として保存
    p_old2(i) = p_old(i)

    ! 現ステップの圧力を前ステップの圧力として保存
    p_old(i) = p(i)

  enddo
  !$OMP end parallel do

end subroutine solve_ppe
end module mod_sph_solve_ppe