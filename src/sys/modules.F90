! 共有変数および粒子属性の定義

! ---------------------    モジュール定義   --------------------------------
module mpn_code
  implicit none

  integer , parameter :: MPN_MPPDE      = 0
  integer , parameter :: MPN_BOX        = 1 
  integer , parameter :: MPN_FLUID      = 2
  integer , parameter :: BOX_NO_SLIP    = 1
  integer , parameter :: BOX_FREE_SLIP  = 2
  integer , parameter :: BOX_INFLOW     = 3
  integer , parameter :: BOX_OUTFLOW    = 4
  integer , parameter :: BOX_NEUMANN    = 1
  integer , parameter :: BOX_DIRICHLET  = 2

  integer, parameter, public :: NPRES_DIRICHLET = 0
  integer, parameter, public :: NPRES_ACTIVE    = 1
  integer, parameter, public :: NPRES_NEUMANN   = 2

end module mpn_code

module glb_ary
  implicit none

! ---- 粒子属性 ----------------------------
! --- 入出力用属性 ----------
  ! 計算座標は近傍探索・重み評価用，物理座標は時間発展用，参照座標はMPPDE用．
  real(8), allocatable , save :: xyz_comp(:,:)
  real(8), allocatable , save :: xyz_phys(:,:)
  real(8), allocatable , save :: xyz_ref(:,:)
  real(8), allocatable , save :: vel(:,:)
  real(8), allocatable , save :: vel_star(:,:)
  real(8), allocatable , save :: vel_mag(:)
  real(8), allocatable , save :: vorticity(:,:)
  real(8), allocatable , save :: fmass(:), rho(:), fnu(:)
  real(8), allocatable , save :: acc_body(:,:),p(:)
  real(8), allocatable, save :: p_old(:), p_old2(:)
  real(8), allocatable , save :: pnorm(:,:), pdist(:)

  real(8), allocatable , save :: Pe(:)
  real(8), allocatable , save :: alpha_mppde(:)
  real(8), allocatable , save :: theta_uw(:)
  real(8), allocatable , save :: source_ppe(:)

  real(8), allocatable , save :: wall_distance(:) 
  real(8), allocatable , save :: wall_sdf(:) 
  real(8), allocatable , save :: wall_norm(:,:) 
  real(8), allocatable , save :: closest_wall(:,:) 

! --- 確認用 ----------
  integer, allocatable , save :: particle_id_orig(:)  ! 元の粒子番号（n_particle個）
  integer, allocatable , save :: mpn(:)
  integer, allocatable , save :: ppe_row_type(:)
  integer, allocatable , save :: mppde_row_type(:)
  integer, allocatable , save :: bc_p(:)
  integer, allocatable , save :: bc_v(:)
  integer, allocatable , save :: flag_np(:)

! --- 近傍粒子情報 ----------
! search_by_llで設定
  integer, allocatable , save :: numt(:)  ! 近傍粒子数
  integer, allocatable , save :: kpart(:,:)  ! 近傍粒子番号

  real(8), allocatable , save :: densn(:)  ! 密度

  real(8), allocatable , save :: tau_1(:)  ! vms1
  real(8), allocatable , save :: tau_2(:)  ! vms2
  integer, allocatable , save :: min_id(:)    ! 

  real(8), allocatable , save :: acc_visc(:,:)

  real(8), allocatable , save :: rhs_ppe  (:), work_ppe  (:), mat_diag  (:), mat_coef  (:,:)  ! PPE右辺・作業配列とPPE/MPPDE共用係数行列
  real(8), allocatable , save :: rhs_mppde(:), sol_mppde(:), sol_mppde_old(:), sol_mppde_old2(:), hii_w(:), hij_w(:,:)  ! MPPDE用
  ! VM-SPH: particle-wise dense blocks (row, column, neighbor, particle).
  real(8), allocatable, save :: work_vmsph(:,:), rhs_vmsph(:,:), source_vmsph(:,:)
  real(8), allocatable, save :: mat_diag_vmsph(:,:,:), mat_coef_vmsph(:,:,:,:)
  ! VM-SPH-only stencil, including the reference-particle neighbors.
  integer, allocatable, save :: numt_vmsph(:), kpart_vmsph(:,:), donor_vmsph(:)
  real(8), allocatable, save :: sol_vmsph(:,:), sol_vmsph_old(:,:), sol_vmsph_old2(:,:)
  real(8), allocatable, save :: hii_vmsph(:,:,:) ! inverse diagonal blocks
  real(8), allocatable , save :: acc_pres(:,:) 

  real(8), allocatable , save :: vel_ref(:)
  real(8), allocatable , save :: monitor(:)
  real(8), allocatable , save :: hessian_norm(:)
  real(8), allocatable , save :: monitor_tmp(:)
  real(8), allocatable , save :: matJ(:,:,:)
  real(8), allocatable , save :: matJ_tmp(:,:,:)
  real(8), allocatable , save :: flux(:,:,:)
  real(8), allocatable , save :: rhs_out(:,:)

  real(8), allocatable , save :: vel_c(:,:)
  real(8), allocatable , save :: vel_w(:,:)
  real(8), allocatable , save :: vel_ale(:,:)
  real(8), allocatable , save :: acc_advec(:,:)

  real(8), allocatable , save :: jacobian(:,:,:)
  real(8), allocatable , save :: detJ(:)
  real(8), allocatable , save :: w_ct(:)
  real(8), allocatable , save :: sm_vel_tmp(:,:)
  real(8), allocatable , save :: spacing_min_ratio(:)
  real(8), allocatable , save :: spacing_max_ratio(:)
  real(8), allocatable , save :: spacing_eq_ratio_0(:)
  real(8), allocatable , save :: spacing_eq_ratio(:)
  real(8), allocatable , save :: ale_limit_factor(:)

  real(8), allocatable , save :: gradv_contract(:)
  real(8), allocatable , save :: c_grad_div_v(:)

  integer, allocatable , save :: gid(:)

  real(8), allocatable , save :: cgd(:), cgp(:), cgq(:), cgr(:), cgw(:)
  real(8), allocatable , save :: zerone(:)
  real(8), allocatable , save  ::  cgr0(:)
  real(8), allocatable , save  ::  cgv(:), cgt(:), cgpd(:)
  real(8), allocatable , save  :: cgs(:), cgsd(:)

  real(8), allocatable , save :: cgd_w(:), cgp_w(:), cgq_w(:), cgr_w(:), cgw_w(:)
  real(8), allocatable , save :: zerone_w(:)
  real(8), allocatable , save  ::  cgr0_w(:)
  real(8), allocatable , save  ::  cgv_w(:), cgt_w(:), cgpd_w(:)
  real(8), allocatable , save  :: cgs_w(:), cgsd_w(:)

  real(8), allocatable , save :: cgd_vmsph(:,:), cgp_vmsph(:,:), cgq_vmsph(:,:), cgr_vmsph(:,:), cgw_vmsph(:,:)
  real(8), allocatable , save :: zerone_vmsph(:,:)
  real(8), allocatable , save :: cgr0_vmsph(:,:)
  real(8), allocatable , save :: cgv_vmsph(:,:), cgt_vmsph(:,:), cgpd_vmsph(:,:)
  real(8), allocatable , save :: cgs_vmsph(:,:), cgsd_vmsph(:,:)

  real(8), save               :: xyz_max(3), xyz_min(3)

  real(8), allocatable , save :: div_v(:)
  real(8), allocatable , save :: test(:)

end module glb_ary

module glb_scr
  implicit none 
  ! 時間離散化：0はISPH，1はVMSPH．
  integer, parameter :: METHOD_ISPH = 0, METHOD_VMSPH = 1
  ! 粒子移動方式：0はEuler，1はALE．
  integer, parameter :: FRAME_EULER = 0, FRAME_ALE = 1
  integer            :: method
  integer            :: frame_type
  logical            :: CAVITY, KARMAN, TGV, B_STEP
  logical            :: moving_monitor, PCT, mppde_switch
  integer , save     :: pattern_karman
  real(8) , save     :: dt, h_length, dx, eps
  real(8) , save     :: alpha_h,monitor_max
  real(8) , save     :: gravity
  real(8) , save     :: pi 
  real(8) , save     :: tm
  real(8) , save     :: h_kernel
  real(8) , save     :: EP
  real(8) , save     :: b_slip 
  real(8) , save     :: r_s
  real(8) , parameter:: lambda_LS = 1.d-2
  real(8) , parameter:: lambda_SM = 1.d-2
  real(8) , parameter:: C_ops  = 0.2d0
  real(8) , parameter:: C_opps = 0.9d0
  real(8) , parameter:: C_dps  = 1.0d0
  real(8) , parameter:: C_LES  = 1.d0
  real(8) , parameter:: frs     = 0.7d0
  real(8) , parameter:: vic     = 1.2d0

  integer, save      :: ndim
  integer, save      :: ndof
  integer, save      :: n_basis

  integer , save     :: n_particle, n_particle_input  ! 全粒子数
  integer , save     :: ppn
  integer , save     :: nstep, max_neighbor
  integer , save     :: output_interval, irflug,  nsurf, kout
  integer , save     :: total_out
  integer , save     :: kmat
  integer , save     :: flag_eigen 
  integer , save     :: vel_step
  integer , save     :: num_iter

  real(8) , save     :: end_time, step_time
  real(8) , save     :: rho_w, rho_sediment

  real(8) , save     :: amp, wave_period

  real(8),  save :: v_bstep
  real(8),  save :: h_step
  real(8),  save :: xminmax_bstep(2)
  real(8),  save :: xystep_bstep(2)
  real(8),  save :: yminmax_bstep(2)

  real(8),  save :: v_TGV
  real(8),  save :: v_cavity
  
  real(8),  save :: v_karman
  real(8),  save :: D_diameter
  real(8),  save :: D_center(2)
  real(8),  save :: xminmax_karman(2)
  real(8),  save :: yminmax_karman(2)

! === 座標変換用 ===
  integer, save :: nct
! =====================================

end module glb_scr

module glb_fio
  implicit none
  integer       :: rf1, rf2, rf3
  integer       :: wf1 , wf3, wf4, wf5, wf6, wf7,wf8,wf9
end module glb_fio

! 高速化用
module glb_ary_fj
  implicit none

  real(8), allocatable , save :: w_ij(:,:)  ! 配列形状：(max_neighbor, n_particle)

end module glb_ary_fj

module glb_link
  implicit none
  integer , allocatable , save :: cell_no_ip(:), ip_no_cell(:)
  integer , allocatable , save :: np_ic(:), ipst_ic_l(:)
  integer , allocatable , save :: flag_box_cell(:)
  integer , save :: nc1, nc2, nc3, ncel
end module glb_link
