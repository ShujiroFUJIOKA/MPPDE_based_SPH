! 計算配列の確保
! -------------------  配列の確保  ------------------------------
subroutine allocate_a 
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use glb_link
  implicit none

  integer ::  i

! --- デバッグ用 -------------------------
  allocate  ( particle_id_orig(n_particle) )  ! 元の粒子番号

! --- 時間積分中に使用する配列 -------------------------
  allocate  ( xyz_comp    (3,n_particle))
  allocate  ( xyz_phys(3,n_particle))
  allocate  ( xyz_ref(3,n_particle))
  allocate  ( vel    (3,n_particle) )
  allocate  ( vel_star(3,n_particle) )
  allocate  ( vel_mag(n_particle) )
  allocate  ( vorticity (3,n_particle))
  allocate  ( pnorm(3,n_particle) )
  allocate  ( source_ppe      (n_particle) )
  allocate  ( Pe       (n_particle) )
  allocate  ( alpha_mppde (n_particle) )
  allocate  ( theta_uw (n_particle) )
  allocate  ( wall_distance (n_particle) )
  allocate  ( wall_sdf (n_particle) )
  allocate  ( wall_norm (3,n_particle) )
  allocate  ( closest_wall (3,n_particle) )

! --- 固定値・初期化用配列 -------
! 初期化用配列と時間発展に伴う補助配列を含む．
! 粒子番号の対応に注意
  allocate  ( fmass     (n_particle) )
  allocate  ( rho       (n_particle) )
  allocate  ( fnu       (n_particle) )
  allocate  ( acc_body    (3,n_particle) )
  allocate  ( pdist   (n_particle) )
  allocate  ( ppe_row_type      (n_particle) )
  allocate  ( mppde_row_type(n_particle) )
  allocate  ( mpn       (n_particle) )
  allocate  ( bc_p   (n_particle) )
  allocate  ( bc_v   (n_particle) )
  allocate  ( flag_np   (n_particle) )

  allocate  ( jacobian    (3,3,n_particle) )
  allocate  ( detJ          (n_particle) )
  allocate  ( w_ct          (n_particle) )
  allocate  ( sm_vel_tmp  (3,n_particle) )
  allocate  ( spacing_min_ratio    (n_particle) )
  allocate  ( spacing_max_ratio    (n_particle) )
  allocate  ( spacing_eq_ratio_0  (n_particle) )
  allocate  ( spacing_eq_ratio    (n_particle) )
  allocate  ( ale_limit_factor   (n_particle) )

  allocate  ( gradv_contract(n_particle))
  allocate  ( c_grad_div_v(n_particle)  )
! --- 時間積分中の作業配列 -------------------------
  allocate  ( gid     (n_particle) )
  allocate  ( rhs_ppe     (n_particle) )
  allocate  ( cgd   (n_particle) )
  allocate  ( cgp   (n_particle) )
  allocate  ( cgq   (n_particle) )
  allocate  ( cgr   (n_particle) )
  allocate  ( cgw   (n_particle) )
  allocate  (cgr0(n_particle))
  allocate  (cgv(n_particle))
  allocate  (cgt(n_particle))
  allocate  (cgpd(n_particle))
  allocate  (cgs(n_particle))
  allocate  (cgsd(n_particle))
  allocate  (mat_diag(n_particle) )
  allocate  (mat_coef(max_neighbor+1,n_particle) )
  allocate  ( work_ppe    (n_particle)     )

  allocate  ( rhs_mppde   (ndim*n_particle) )  
  allocate  ( cgd_w (ndim*n_particle) )  
  allocate  ( cgp_w (ndim*n_particle) )  
  allocate  ( cgq_w (ndim*n_particle) )  
  allocate  ( cgr_w (ndim*n_particle) )  
  allocate  ( cgw_w (ndim*n_particle) )  
  allocate  ( cgr0_w(ndim*n_particle))
  allocate  ( cgv_w (ndim*n_particle))
  allocate  ( cgt_w (ndim*n_particle))
  allocate  ( cgpd_w(ndim*n_particle))
  allocate  ( cgs_w (ndim*n_particle))
  allocate  ( cgsd_w(ndim*n_particle))
  allocate  ( hii_w (ndim*n_particle) )
  allocate  ( hij_w (ndim*max_neighbor+1,ndim*n_particle) )
  allocate  ( sol_mppde  (ndim*n_particle)     )
  allocate  ( sol_mppde_old  (ndim*n_particle)     )
  allocate  ( sol_mppde_old2 (ndim*n_particle)     )
  allocate  ( zerone_w(ndim*n_particle) )
  ndof = ndim + 1
  allocate  (mat_diag_vmsph(ndof,ndof,n_particle) )
  allocate  (mat_coef_vmsph(ndof,ndof,max_neighbor,n_particle) )
  allocate  ( work_vmsph    (ndof,n_particle)     )

  allocate  ( source_vmsph(ndof,n_particle) )
  allocate  ( rhs_vmsph   (ndof,n_particle) )  
  allocate  ( cgd_vmsph   (ndof,n_particle) )  
  allocate  ( cgp_vmsph   (ndof,n_particle) )  
  allocate  ( cgq_vmsph   (ndof,n_particle) )  
  allocate  ( cgr_vmsph   (ndof,n_particle) )  
  allocate  ( cgw_vmsph   (ndof,n_particle) )  
  allocate  ( cgr0_vmsph  (ndof,n_particle))
  allocate  ( cgv_vmsph   (ndof,n_particle))
  allocate  ( cgt_vmsph   (ndof,n_particle))
  allocate  ( cgpd_vmsph  (ndof,n_particle))
  allocate  ( cgs_vmsph   (ndof,n_particle))
  allocate  ( cgsd_vmsph  (ndof,n_particle))
  allocate  ( hii_vmsph   (ndof,ndof,n_particle) )
  allocate  ( sol_vmsph  (ndof,n_particle)     )
  allocate  ( sol_vmsph_old  (ndof,n_particle)     )
  allocate  ( sol_vmsph_old2 (ndof,n_particle)     )
  allocate  ( zerone_vmsph(ndof,n_particle) )


  allocate  ( densn (n_particle) )
  allocate  ( tau_1 (n_particle) )
  allocate  ( tau_2 (n_particle) )
  allocate  ( min_id(n_particle) )
  allocate  ( acc_visc (3,n_particle) )
  allocate  ( p     (n_particle) )
  allocate  (p_old(n_particle))
  allocate  (p_old2(n_particle))
  allocate  ( zerone(n_particle) )
  allocate  ( acc_pres  (3,n_particle) )  

  allocate  ( div_v    (n_particle) )
  allocate  ( test    (n_particle) ) 

  allocate  ( vel_ref (n_particle) ) 
  allocate  ( monitor (n_particle) ) 
  allocate  ( monitor_tmp (n_particle) ) 
  allocate  ( hessian_norm (n_particle) ) 
  allocate  ( matJ    (ndim,ndim,n_particle) ) 
  allocate  ( matJ_tmp    (ndim,ndim,n_particle) ) 
  allocate  ( flux    (ndim,ndim,n_particle) ) 
  allocate  ( rhs_out    (3,n_particle) ) 

  allocate  ( vel_c(3,n_particle) )
  allocate  ( vel_w  (3,n_particle) )
  allocate  ( vel_ale  (3,n_particle) )
  allocate  ( acc_advec  (3,n_particle) )

  allocate( numt(n_particle) )
  allocate( kpart(max_neighbor,n_particle) )
  allocate( w_ij(max_neighbor,n_particle) )

  allocate( cell_no_ip(n_particle) )
  allocate( ip_no_cell(n_particle) )

  vel = 0.d0
  fmass = 0.d0; rho = 0.d0; fnu=0.d0
  acc_body = 0.d0; p=0.d0
  densn=0.d0
  work_ppe=0.d0
  work_vmsph=0.d0; rhs_vmsph=0.d0; source_vmsph=0.d0
  mat_diag_vmsph=0.d0; mat_coef_vmsph=0.d0; hii_vmsph=0.d0
  sol_vmsph=0.d0; sol_vmsph_old=0.d0; sol_vmsph_old2=0.d0
  tau_1=0.d0; tau_2=0.d0
  xyz_comp=0.d0
  xyz_phys=0.d0
  xyz_ref=0.d0
  vel_ale=0.d0
  sol_mppde=0.d0
  sol_mppde_old=0.d0
  sol_mppde_old2 = 0.d0
  rhs_mppde=0.d0
  acc_visc=0.d0
  vorticity=0.d0
  p_old  = 0.d0
  p_old2 = 0.d0
  
return
end subroutine allocate_a
