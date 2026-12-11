! メインプログラム：初期化と時間積分
! ---------------------------------------------------------------------
! 非圧縮性流体解析（ISPH）

! :::     3次元
! 2010年8月10日

! 作成：Prof. Asai（構造工学研究室）

! ---------------------------------------------------------------------

! :::     2次元・3次元拡張版
! 拡張手法：Diff-Sum，GC，(O)PS，DS，3-step_frs，surface fit

! 2022年1月30日

! 拡張：Kumpei Tsuji（構造工学研究室）

! ---------------------------------------------------------------------

! ***************************************************************
! メインプログラム
! ***************************************************************
program main
#include <petsc/finclude/petscksp.h>
  use petscksp
  use mpn_code
  use glb_scr
  use glb_ary
  use glb_fio

  use mod_sph_input, only: input0, input
  use mod_sph_flopen, only: flopen, flclose
  use mod_sph_output, only: make_vtk_binary, make_vtk_binary_glb
  use mod_sph_mk_lint_list, only: mk_link_list
  use mod_sph_search_by_ll, only: search_by_ll
  use mod_sph_ct_define_karman, only: ct_define_karman
  use mod_sph_ct_define_bstep, only: ct_define_bstep
  use mod_sph_ct_define_cavity, only: ct_define_cavity
  use mod_sph_measure_cavity, only: measure_cavity
  use mod_sph_measure_karman, only: measure_karman
  use mod_sph_measure_bstep, only: measure_bstep
  use mod_sph_measure_TGV, only: measure_TGV
  use mod_sph_calc_jacobi, only: calc_jacobian
  use mod_sph_calc_ale_vel, only: calc_ale_vel
  use mod_sph_lim_ale_vel, only: lim_ale_vel
  use mod_sph_predictor, only: predictor
  use mod_sph_velocity_terms, only: calc_velocity_terms
  use mod_sph_advection_terms, only: calc_advection_terms
  use mod_sph_monitor, only: calc_monitor
  use mod_sph_assemble_ppe, only: assemble_ppe
  use mod_sph_solve_ppe, only: solve_ppe
  use mod_sph_pressure_gradient, only: calc_pressure_gradient
  use mod_sph_particle_position, only: update_particle_position
  use mod_sph_corrector, only: corrector

  implicit none
  PetscErrorCode :: ierr
  integer :: nst
  integer :: i

  integer(8):: ti,tf,tr
  integer(8) :: t0, t1
  integer :: u_timing

  real(8) :: time_setup
  real(8) :: time_jacobi
  real(8) :: time_velocity
  real(8) :: time_monitor
  real(8) :: time_ale
  real(8) :: time_advection
  real(8) :: time_predictor
  real(8) :: time_ppe_assemble
  real(8) :: time_ppe_solve
  real(8) :: time_pressure_grad
  real(8) :: time_corrector
  real(8) :: time_position
  real(8) :: time_output

  real(8) :: time_total
  real(8) :: time_sum
  real(8) :: time_other

  real(8):: v_tmp
  real(8):: L_karman

  PetscCallA(PetscInitialize(ierr))

  call flopen 
  call input0

  pi = dacos(-1.d0)
  h_kernel = 1.2d0*dx
  r_s = 1.2d0*dx  ! LS-SPH基底の尺度変換長さ

  call system('rm -r ./output_vtk') 
  call system('mkdir ./output_vtk') 
  call system('rm -r ./cavity_csv') 
  call system('rm -r ./karman_csv') 
  call system('rm -r ./bstep_csv') 
  call system('rm -r ./TGV_csv') 

  if(CAVITY)then
    call system('mkdir ./cavity_csv') 
  endif
  if(KARMAN)then
    call system('mkdir ./karman_csv') 
  endif
  if(B_STEP)then
    call system('mkdir ./bstep_csv') 
  endif
  if(TGV)then
    call system('mkdir ./TGV_csv') 
  endif

if(ndim.eq.3)then
  write(*,*) "### 3-DIM ANALISIS START ###"
  max_neighbor = 250;  nsurf=48
else
  write(*,*) "### 2-DIM ANALISIS START ###"
  max_neighbor =  40;  nsurf=13
endif

  write(*,*)'number of neighboring particle = ',max_neighbor
  write(*,*)'hh=',h_kernel,'nband=',max_neighbor,'nserf=',nsurf

  read(rf2,*) n_particle_input  ! 全入力粒子数
  n_particle = n_particle_input
  write(*,*)'number of particles: np = ',n_particle_input

  call allocate_a 
  call input
  ! 初期物理座標を計算座標と一致させる．Eulerでは粒子移動速度をゼロに保つ．
  xyz_phys(:,:) = xyz_comp(:,:)
  vel_ale(:,:) = 0.d0

  xyz_max(:) = -10e5 ; xyz_min(:) = 10e5

  do i = 1, n_particle
    if(xyz_comp(1,i) .gt. xyz_max(1))  xyz_max(1)=xyz_comp(1,i)
    if(xyz_comp(1,i) .lt. xyz_min(1))  xyz_min(1)=xyz_comp(1,i)
    if(xyz_comp(2,i) .gt. xyz_max(2))  xyz_max(2)=xyz_comp(2,i)
    if(xyz_comp(2,i) .lt. xyz_min(2))  xyz_min(2)=xyz_comp(2,i)

if(ndim.eq.3)then
    if(xyz_comp(3,i) .gt. xyz_max(3))  xyz_max(3)=xyz_comp(3,i)
    if(xyz_comp(3,i) .lt. xyz_min(3))  xyz_min(3)=xyz_comp(3,i)
endif

  enddo

  xyz_max(1) = xyz_max(1) + 1.d0*dx
  xyz_min(1) = xyz_min(1) - 1.d0*dx
  xyz_max(2) = xyz_max(2) + 1.d0*dx
  xyz_min(2) = xyz_min(2) - 1.d0*dx
if(ndim.eq.3)then
  xyz_max(3) = xyz_max(3) + 1.d0*dx
  xyz_min(3) = xyz_min(3) - 1.d0*dx
endif

  write(*,*)'### Debug main: parameters'
  write(*,*)'number of particles = ',n_particle
  write(*,13)h_length,max_neighbor,nsurf
  13 format (' h_length =',f6.2,' , nband =',I4,' , nserf =',I3)
  write(*,*)'xmax, xmin = ', xyz_max(1), ',', xyz_min(1)
  write(*,*)'ymax, ymin = ', xyz_max(2), ',', xyz_min(2)
if(ndim.eq.3)then
  write(*,*)'zmax, zmin = ', xyz_max(3), ',', xyz_min(3)
  write(*,*)' '
endif

  nst = 0
  tm=0.d0

  call make_vtk_binary(nst)  ! 初期状態確認用の出力

  time_setup = 0.d0
  time_jacobi = 0.d0
  time_velocity = 0.d0
  time_monitor = 0.d0
  time_ale = 0.d0
  time_advection = 0.d0
  time_predictor = 0.d0
  time_ppe_assemble = 0.d0
  time_ppe_solve = 0.d0
  time_pressure_grad = 0.d0
  time_corrector = 0.d0
  time_position = 0.d0
  time_output = 0.d0

  ! 時間計測ファイルを開く．
  open(newunit=u_timing, &
  file='timing.dat', &
  status='replace', &
  action='write')

  write(u_timing,'(A)') &
  '# step time total setup jacobi velocity monitor ale advection predictor ' // &
  'ppe_assemble ppe_solve pressure_grad corrector position output other'

  flush(u_timing)

  call system_clock(count=ti, count_rate=tr)

  call system_clock(t0)
  write(*,*)'subroutine mk_link_list start'
  call mk_link_list  ! 参照先：mk_link_list.F90
  write(*,*)'subroutine mk_link_list end'

  write(*,*)'subroutine search_by_ll start'
  call  search_by_ll( numt, kpart )  ! 参照先：search_by_ll.F90
  write(*,*)'subroutine search_by_ll end'

  ! 初期座標変換はPCTで制御する．粒子移動方式とは独立．
  if(PCT)then
      write(*,*)'subroutine define_coordinate_transformation start'
      if(CAVITY)then
        if(ndim.eq.2)then
          call  ct_define_cavity  ! 参照先：ct_define_cavity.F90
        endif
      elseif(KARMAN)then
        call  ct_define_karman  ! 参照先：ct_define_karman.F90
      elseif(B_STEP)then
        call  ct_define_bstep  ! 参照先：ct_define_bstep.F90
      endif
      write(*,*)'subroutine define_coordinate_transformation end'
  endif
  ! 初期座標変換後の物理座標を参照座標として固定する．
  xyz_ref(:,:) = xyz_phys(:,:)
  call make_vtk_binary_glb(0)  ! 初期状態確認用の出力

  call system_clock(t1)
  time_setup = time_setup + dble(t1-t0)/dble(tr)

  ! ***************************************************************
  ! 時間積分ループ開始
  ! ***************************************************************
  do nst=1,nstep
    if(CAVITY)then
      if(nst.le.1000)then
        v_cavity=1.d2*(1.d0-dcos(pi*dble(nst)*dt/(1000.d0*dt)))/2.d0
      else
        v_cavity=1.d2
      endif

      do i=1,n_particle
        if(xyz_comp(2,i).ge.100.d0-5.d-2*dx)then
          vel(1,i) = v_cavity
        endif
      enddo
    endif

    write(*,*) "============================================"
    write(*,10) nst
    10 format('  nst =',i7)

    if(nst.ge.1)   tm=tm+dt 
    write(*,*)"  time =",tm

    if(nst.eq.1)then
      call system_clock(t0)
      if(KARMAN)then
        if(pattern_karman.eq.1)then
          L_karman=40.d0*D_diameter
        else
          L_karman=80.d0*D_diameter
        endif
        do i=1,n_particle
          if(mpn(i).eq.MPN_FLUID)then
              vel(1,i) = v_karman + 0.1d0*v_karman*dsin(2.d0*pi/(L_karman)*xyz_phys(2,i))
          endif
        enddo
      endif

      write(*,*)'subroutine initial_measure start'
      if(CAVITY) call measure_cavity(0)
      if(KARMAN) call measure_karman(0)
      if(B_STEP) call measure_bstep(0)
      if(TGV)    call measure_TGV(0)
      write(*,*)'subroutine initial_measure end'

      call system_clock(t1)
      time_setup = time_setup + dble(t1-t0)/dble(tr)
    endif

    call system_clock(t0)
    write(*,*)'subroutine calc_jacobian start'
    if(frame_type == FRAME_ALE .or. nst == 1) call calc_jacobian(nst)
    write(*,*)'subroutine calc_jacobian end'
    call system_clock(t1)
    time_jacobi = time_jacobi + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call calc_velocity_terms
    call system_clock(t1)
    time_velocity = time_velocity + dble(t1-t0)/dble(tr)

    if(frame_type == FRAME_ALE)then
      call system_clock(t0)
      call calc_monitor(nst)
      call system_clock(t1)
      time_monitor = time_monitor + dble(t1-t0)/dble(tr)

      call system_clock(t0)
      call calc_ale_vel(nst)
      call lim_ale_vel
      call system_clock(t1)
      time_ale = time_ale + dble(t1-t0)/dble(tr)
    endif

    call system_clock(t0)
    call calc_advection_terms
    call system_clock(t1)
    time_advection = time_advection + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call predictor(nst)
    call system_clock(t1)
    time_predictor = time_predictor + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call assemble_ppe(nst)
    call system_clock(t1)
    time_ppe_assemble = time_ppe_assemble + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call solve_ppe(nst)
    call system_clock(t1)
    time_ppe_solve = time_ppe_solve + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call calc_pressure_gradient
    call system_clock(t1)
    time_pressure_grad = time_pressure_grad + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call corrector(nst)
    call system_clock(t1)
    time_corrector = time_corrector + dble(t1-t0)/dble(tr)

    call system_clock(t0)
    call update_particle_position
    call system_clock(t1)
    time_position = time_position + dble(t1-t0)/dble(tr)

    if(mod(nst,output_interval).eq.0)then
      call system_clock(t0)
      if(CAVITY) call measure_cavity(nst)
      if(KARMAN) call measure_karman(nst)
      if(B_STEP) call measure_bstep(nst)
      if(TGV)    call measure_TGV(nst)
      call make_vtk_binary(nst)
      call make_vtk_binary_glb(nst)
      write(*,*)'end subroutine outpt'
      call system_clock(t1)
      time_output = time_output + dble(t1-t0)/dble(tr)
    endif
    call system_clock(tf)

    time_total = dble(tf-ti)/dble(tr)

    time_sum = time_setup &
             + time_jacobi &
             + time_velocity &
             + time_monitor &
             + time_ale &
             + time_advection &
             + time_predictor &
             + time_ppe_assemble &
             + time_ppe_solve &
             + time_pressure_grad &
             + time_corrector &
             + time_position &
             + time_output

    time_other = max(0.d0, time_total-time_sum)

    if(mod(nst,100).eq.0)then
      write(u_timing,'(I8,16(1X,ES16.8))') &
        nst,              &
        tm,               &
        time_total,       &
        time_setup, &
        time_jacobi, &
        time_velocity, &
        time_monitor, &
        time_ale, &
        time_advection, &
        time_predictor, &
        time_ppe_assemble, &
        time_ppe_solve, &
        time_pressure_grad, &
        time_corrector, &
        time_position, &
        time_output, &
        time_other
    endif
  end do
  call system_clock(tf)
  time_total = dble(tf-ti)/dble(tr)
    time_sum = time_setup &
             + time_jacobi &
             + time_velocity &
             + time_monitor &
             + time_ale &
             + time_advection &
             + time_predictor &
             + time_ppe_assemble &
             + time_ppe_solve &
             + time_pressure_grad &
             + time_corrector &
             + time_position &
             + time_output

  time_other = max(0.d0,time_total-time_sum)
  write(u_timing,*) "======================================================================="
  write(u_timing,'(I8,16(1X,ES16.8))') &
  nstep,              &
  tm,               &
  time_total,       &
  time_setup, &
  time_jacobi, &
  time_velocity, &
  time_monitor, &
  time_ale, &
  time_advection, &
  time_predictor, &
  time_ppe_assemble, &
  time_ppe_solve, &
  time_pressure_grad, &
  time_corrector, &
  time_position, &
  time_output, &
  time_other

  ! ***************************************************************
  ! 時間積分ループ終了
  ! ***************************************************************

  close(u_timing)
  call flclose
  
  call finalize_poisson_particle()
  PetscCallA(PetscFinalize(ierr))
end program main
