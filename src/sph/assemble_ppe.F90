! 圧力Poisson方程式の構築
module mod_sph_assemble_ppe
  implicit none
  private
  public :: assemble_ppe
contains
subroutine assemble_ppe(nst)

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
  integer :: i
!$OMP parallel default(none)  &
!$OMP shared(work_ppe,rhs_ppe,source_ppe,mat_diag,mat_coef) &
!$OMP shared(mpn,n_particle,p,nst,rho) &
!$OMP shared(gid) &
!$OMP shared(gradv_contract,c_grad_div_v) &
!$OMP private(i)

!$OMP do
  do i = 1, n_particle

    work_ppe(i)  = 0.d0
    rhs_ppe(i)   = 0.d0
    source_ppe(i) = 0.d0
    mat_diag(i) = 0.d0
    mat_coef(:,i) = 0.d0
    gid(i) = i-1

    if(mpn(i).le.MPN_BOX) cycle

    call assemble_ppe_particle(i)

    work_ppe(i)  = work_ppe(i) - rho(i)*(gradv_contract(i) + c_grad_div_v(i))
    rhs_ppe(i)   = work_ppe(i)
    source_ppe(i) = work_ppe(i)

    if(nst.gt.1)then
      work_ppe(i) = p(i)
    endif
  enddo
!$OMP end do
!$OMP end parallel

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn) &
!$OMP shared(ppe_row_type,bc_p) &
!$OMP private(i)

!$OMP do
  do i = 1, n_particle
    if(mpn(i).eq.MPN_FLUID)then
      ppe_row_type(i) = NPRES_ACTIVE
    else
      if(bc_p(i).eq.BOX_DIRICHLET)then
        ppe_row_type(i) = NPRES_DIRICHLET
      else
        ppe_row_type(i) = NPRES_NEUMANN
      endif
    endif
  enddo
!$OMP end do
!$OMP end parallel

end subroutine assemble_ppe

subroutine assemble_ppe_particle(i)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i

  real(8) :: matM_vstar(n_basis*ndim,n_basis*ndim)
  real(8) :: ls_op_p(n_basis,n_basis)
  integer :: flag_coupled

  call calc_ppe_ls_matrices(i, matM_vstar, ls_op_p, flag_coupled)

  call assemble_ppe_row(i, ls_op_p)

  call assemble_ppe_velocity_source(i, matM_vstar, flag_coupled)

end subroutine assemble_ppe_particle

subroutine assemble_ppe_row(i, ls_op_p)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i
  real(8), intent(in) :: ls_op_p(n_basis,n_basis)

  integer :: j, k, bc_p_k, k_bound
  real(8) :: xyz_i_phys(ndim), dxyz_phys(ndim), normal(ndim)
  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)
  real(8) :: dhl_sdf(ndim),dhl_tmp(ndim)
  real(8) :: vol_k, coef, wij, dot, dist_phys, wall_factor
  real(8) :: delP, proj
  real(8) :: vecp(n_basis)
  real(8) :: deriv_p(n_basis)

  xyz_i_phys = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  do j = 1, numt(i)
    k = kpart(j,i)

    vol_k   = fmass(k)/rho(k)
    dxyz_phys(:) = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij)
    wall_factor = 1.d0
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif

    coef = vol_k*wall_factor*wij

    if(mpn(k).eq.MPN_FLUID)then
      call set_vecp_LS(dxyz_phys,vecp)
      call matvec_mul(ls_op_p, vecp, deriv_p)
      deriv_p(:) = coef*deriv_p(:)
      proj = -sum(deriv_p(ndim+1:2*ndim))
      mat_diag(i) = mat_diag(i) + proj
      mat_coef(numt(i)+1,i) = mat_coef(numt(i)+1,i) + proj
      mat_coef(j,i)         = -proj
    else
      bc_p_k = bc_p(k)
      
      if(bc_p_k.eq.BOX_DIRICHLET)then
        call set_vecp_LS(dxyz_phys,vecp)
        call matvec_mul(ls_op_p, vecp, deriv_p)
        deriv_p(:) = coef*deriv_p(:)
        proj = -sum(deriv_p(ndim+1:2*ndim))
        mat_diag(i) = mat_diag(i) + proj
        mat_coef(numt(i)+1,i) = mat_coef(numt(i)+1,i) + proj
        mat_coef(j,i)         = -proj
      elseif(bc_p_k.eq.BOX_NEUMANN)then
        normal(:) = pnorm(1:ndim,k)
        call set_vecq_LS(normal,dxyz_phys,vecp)
        call matvec_mul(ls_op_p, vecp, deriv_p)
        deriv_p(:) = coef*deriv_p(:)
        proj = -sum(deriv_p(ndim+1:2*ndim))
        mat_diag(i) = mat_diag(i) + proj
        delP = r_s*rho(k)*dot_product(acc_visc(1:ndim,k)+acc_body(1:ndim,k), normal(:))
        work_ppe(i) = work_ppe(i) + proj*delP
      endif
    endif

  enddo

end subroutine assemble_ppe_row

subroutine assemble_ppe_velocity_source(i, matM_vstar, flag_coupled)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i
  real(8), intent(inout) :: matM_vstar(n_basis*ndim,n_basis*ndim)
  integer, intent(in) :: flag_coupled
  integer :: j, k, n, ns, ne, bc_p_k, bc_v_k, k_bound

  real(8) :: xyz_i_phys(ndim), vel_i(ndim), dxyz_phys(ndim), dvel(ndim), normal(ndim)
  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)
  real(8) :: dhl_sdf(ndim),dhl_tmp(ndim)
  real(8) :: vol_k, coef, wij, dot, dist_phys, rho_over_dt,wall_factor

  real(8) :: vecp(n_basis), rhs_vstar_j(n_basis*ndim)

  real(8) :: rhs_vstar(n_basis*ndim), deriv_v(n_basis*ndim)
  real(8) :: H_rs(n_basis,n_basis), H_rs_vec(n_basis*ndim,n_basis*ndim)
  real(8) :: matM_scalar(n_basis,n_basis), deriv_cols(n_basis,ndim)

  xyz_i_phys = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  vel_i = vel_star(1:ndim,i)

  rhs_vstar   = 0.d0
  deriv_v = 0.d0

  do j = 1, numt(i)

    k = kpart(j,i)

    rhs_vstar_j = 0.d0
    dvel(:) = vel_star(1:ndim,k) - vel_i(:)
    vol_k = fmass(k)/rho(k)
    dxyz_phys(:)  = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij)

    wall_factor = 1.d0
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif

    coef = vol_k*wall_factor*wij

    call set_vecp_LS(dxyz_phys,vecp)

    if(mpn(k).eq.MPN_FLUID)then
      do n = 1, ndim
        ns = n_basis*(n-1) + 1; ne = n_basis*n
        rhs_vstar_j(ns:ne) = dvel(n)*vecp(:)
      enddo
    else

      bc_p_k = bc_p(k)
      bc_v_k = bc_v(k)

      normal(:) = pnorm(1:ndim,k)

      if(bc_v_k.eq.BOX_OUTFLOW)then
        ! 同次Neumann条件： d v / d n = 0
        ! 右辺への寄与はゼロ
        rhs_vstar_j = 0.d0
      else
        do n = 1, ndim
          ns = n_basis*(n-1) + 1
          ne = n_basis*n
          rhs_vstar_j(ns:ne) = normal(n)*vecp(:)*dot_product(normal,dvel)
        enddo
      endif
    endif
    rhs_vstar(:) = rhs_vstar(:) + coef*rhs_vstar_j(:)
  enddo

  call set_H_rs(H_rs)
  if(flag_coupled.eq.0)then
    ! 流体粒子のみの場合は共通スカラーブロックを1回分解する．
    matM_scalar = matM_vstar(1:n_basis,1:n_basis)
    call solve_ls(n_basis, ndim, matM_scalar, H_rs, &
         reshape(rhs_vstar, [n_basis,ndim]), deriv_cols, "Corrector LS_v")
    deriv_v = reshape(deriv_cols, [n_basis*ndim])
  else
    ! 境界条件により速度成分間が連成する．
    H_rs_vec = 0.d0
    call add_diagonal_blocks(H_rs, 1.d0, ndim, H_rs_vec)
    call solve_ls(n_basis*ndim, matM_vstar, H_rs_vec, rhs_vstar, deriv_v, "Corrector LS_v")
  endif
  rho_over_dt = rho(i)/dt
  do n = 1, ndim
    work_ppe(i) = work_ppe(i) + deriv_v(n_basis*(n-1)+n)*rho_over_dt
  enddo

end subroutine assemble_ppe_velocity_source

subroutine calc_ppe_ls_matrices(i, matM_vstar, ls_op_p, flag_coupled)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_ary_fj
  use lssph_kernels
  use matmul_module

  implicit none

  integer, intent(in) :: i
  integer, intent(out) :: flag_coupled

  real(8), intent(out) :: matM_vstar(n_basis*ndim,n_basis*ndim)
  real(8), intent(out) :: ls_op_p(n_basis,n_basis)

  integer :: j, k, n, ns, ne, bc_p_k, bc_v_k,k_bound

  real(8) :: xyz_i_phys(ndim), dxyz_phys(ndim), normal(ndim)
  real(8) :: dhl_sdf(ndim),dhl_tmp(ndim)
  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)
  real(8) :: vol_k, coef, dot, wij, dist_phys, wall_factor

  real(8) :: vecp(n_basis), vecq(n_basis), vecp_normal_flat(n_basis*ndim)

  real(8) :: basis_outer(n_basis,n_basis), matM_vstar_j(n_basis*ndim,n_basis*ndim)
  real(8) :: matM_p(n_basis,n_basis)
  real(8) :: H_rs(n_basis,n_basis)

  matM_p    = 0.d0; matM_vstar = 0.d0; ls_op_p = 0.d0
  H_rs    = 0.d0

  flag_coupled = 0

  call set_H_rs(H_rs)

  xyz_i_phys = xyz_phys(1:ndim,i)
xyz_i_comp = xyz_comp(1:ndim,i)
  do j = 1, numt(i)
    k = kpart(j,i)

    basis_outer   = 0.d0
    matM_vstar_j   = 0.d0
    vecp_normal_flat = 0.d0
    vol_k = fmass(k)/rho(k)
    dxyz_phys(:) = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij)

    wall_factor = 1.d0
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif

    coef = vol_k*wall_factor*wij

    if(mpn(k).eq.MPN_FLUID)then
      call set_vecp_LS(dxyz_phys,vecp)
      call tensor_product(vecp,vecp,basis_outer)
      call add_diagonal_blocks(basis_outer, 1.d0, ndim, matM_vstar_j)
    else
      bc_p_k = bc_p(k)
      bc_v_k = bc_v(k)
      flag_coupled = 1
      normal(:) = pnorm(1:ndim,k)
      call set_vecp_LS(dxyz_phys,vecp)
      if(bc_v_k.eq.BOX_OUTFLOW)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,basis_outer)

        call add_diagonal_blocks(basis_outer, 1.d0, ndim, matM_vstar_j)
      else
        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          vecp_normal_flat(ns:ne) = normal(n)*vecp(:)
        enddo
        call tensor_product(vecp_normal_flat,vecp_normal_flat,matM_vstar_j)
      endif
      if(bc_p_k.eq.BOX_DIRICHLET)then
        call set_vecp_LS(dxyz_phys,vecp)
        call tensor_product(vecp,vecp,basis_outer)
      elseif(bc_p_k.eq.BOX_NEUMANN)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,basis_outer)
      endif
    endif
  
    matM_p(:,:) = matM_p(:,:) + coef*basis_outer(:,:)
    matM_vstar(:,:) = matM_vstar(:,:) + coef*matM_vstar_j(:,:)
  enddo

  call calc_ls_operator(n_basis, matM_p, H_rs, ls_op_p, "Corrector LS_p")

end subroutine calc_ppe_ls_matrices
end module mod_sph_assemble_ppe
