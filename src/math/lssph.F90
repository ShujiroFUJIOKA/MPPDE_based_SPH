! LS-SPHの基底・重み・局所求解
module lssph_kernels
  use glb_scr, only: ndim, n_basis, r_s, h_kernel, pi
  use matmul_module, only: matmat_mul
  use inverse_module, only: matrix_solve_right

  implicit none
  private
  public :: set_H_rs, set_H_rs_B, set_vecp_LS, set_vecp_LS_B, set_vecp_PS
  public :: set_vecq_LS, set_Sgv, calc_ls_operator, solve_ls
  public :: weight_ls, weight_ls_uw, weight_fac_wall

  interface solve_ls
    module procedure solve_ls_derivative, solve_ls_derivatives
  end interface solve_ls

  interface weight_ls_uw
    module procedure weight_ls_uw_phys, weight_ls_uw_comp
  end interface weight_ls_uw

contains
  pure subroutine set_H_rs(H_rs)
    real(8), intent(out) :: H_rs(n_basis,n_basis)
    integer :: n

    H_rs = 0.d0
    do n = 1,n_basis
      if(n.le.ndim)then
        H_rs(n,n) = 1.d0/r_s
      else
        H_rs(n,n) = 2.d0/r_s**2
        if (n.ge.2*ndim + 1) H_rs(n,n) = 1.d0/r_s**2
      endif
    enddo
  end subroutine set_H_rs

  pure subroutine set_H_rs_B(H_rs)
    real(8), intent(out) :: H_rs(n_basis+1,n_basis+1)
    integer :: n

    H_rs = 0.d0
    H_rs(1,1) = 1.d0
    do n = 2,n_basis+1
      if(n-1.le.ndim)then
        H_rs(n,n) = 1.d0/r_s
      else
        H_rs(n,n) = 2.d0/r_s**2
        if (n-1.ge.2*ndim + 1) H_rs(n,n) = 1.d0/r_s**2
      endif
    enddo
  end subroutine set_H_rs_B

  pure subroutine set_vecp_LS(dxyz, vecp)
    real(8), intent(in)  :: dxyz(ndim)
    real(8), intent(out) :: vecp(n_basis)

    vecp = 0.d0
    vecp(1:ndim) = dxyz / r_s
    vecp(ndim+1:2*ndim) = (dxyz*dxyz) / (r_s*r_s)
    vecp(2*ndim+1) = dxyz(1)*dxyz(2) / (r_s*r_s)
if(ndim.eq.3)then
    vecp(2*ndim+2:n_basis) = [ dxyz(2)*dxyz(3)/(r_s*r_s), dxyz(3)*dxyz(1)/(r_s*r_s) ]
endif
  end subroutine set_vecp_LS

  pure subroutine set_vecp_LS_B(dxyz, vecp)
    real(8), intent(in)  :: dxyz(ndim)
    real(8), intent(out) :: vecp(n_basis+1)

    vecp = 0.d0
    vecp(1) = 1.d0
    vecp(2:ndim+1) = dxyz / r_s
    vecp(ndim+2:2*ndim+1) = (dxyz*dxyz) / (r_s*r_s)
    vecp(2*ndim+2) = dxyz(1)*dxyz(2) / (r_s*r_s)
if(ndim.eq.3)then
  vecp(2*ndim+3:n_basis+1) = [ dxyz(2)*dxyz(3)/(r_s*r_s), dxyz(3)*dxyz(1)/(r_s*r_s) ]
endif
  end subroutine set_vecp_LS_B

  pure subroutine set_vecp_PS(dxyz, vecp)
    real(8), intent(in)  :: dxyz(ndim)
    real(8), intent(out) :: vecp(n_basis)

    vecp = 0.d0
    vecp(1:ndim) = dxyz
    vecp(ndim+1:2*ndim) = 0.5d0*dxyz*dxyz
    vecp(2*ndim+1)      = dxyz(1)*dxyz(2)
if(ndim.eq.3)then
  vecp(2*ndim+2:n_basis) = [ dxyz(2)*dxyz(3), dxyz(3)*dxyz(1) ]
endif
  end subroutine set_vecp_PS

  pure subroutine set_vecq_LS(normal,dxyz,vecq)
    real(8), intent(in)  :: normal(ndim), dxyz(ndim)
    real(8), intent(out) :: vecq(n_basis)
  
    vecq(1:ndim) = normal(:)
    vecq(ndim+1:2*ndim) = 2.d0*dxyz(:)*normal(:)/r_s
    vecq(2*ndim+1) = (dxyz(1)*normal(2)+dxyz(2)*normal(1))/r_s
if(ndim.eq.3)then
  vecq(2*ndim+2:n_basis) = [(dxyz(2)*normal(3)+dxyz(3)*normal(2))/r_s, (dxyz(3)*normal(1)+dxyz(1)*normal(3))/r_s]
endif  ! 3次元処理の終了
    end subroutine set_vecq_LS

    pure subroutine set_Sgv(normal,Sgv)
      real(8), intent(in)  :: normal(ndim)
      real(8), intent(out) :: Sgv(ndim,n_basis*ndim)
      integer :: n
      real(8) :: coef
    
      Sgv  = 0.d0
  
if(ndim.eq.3)then
      Sgv(1,  1:3)  = [2.d0*normal(1), normal(2), normal(3)]
      Sgv(1,   10)  =  normal(2); Sgv(1, 19) = normal(3)
      Sgv(2, 10:12) = [normal(1), 2.d0*normal(2), normal(3)]
      Sgv(2,    2)  = normal(1); Sgv(2, 20) = normal(3)
      Sgv(3, 19:21) = [normal(1), normal(2), 2.d0*normal(3)]
      Sgv(3,    3)  = normal(1); Sgv(3, 12) = normal(2)  ! 拘束行列
else
      Sgv(1, 1:2) = [2.d0*normal(1), normal(2)]
      Sgv(1,   6) = normal(2)
      Sgv(2, 6:7) = [normal(1), 2.d0*normal(2)]
      Sgv(2,   2) = normal(1)
endif
    end subroutine set_Sgv

    subroutine calc_ls_operator(n, A, H, C, name)
      integer, intent(in) :: n
      real(8), intent(inout) :: A(:,:)
      real(8), intent(in) :: H(:,:)
      real(8), intent(out) :: C(:,:)
      character(*), intent(in) :: name
      integer :: info, m
  
      call matrix_solve_right(n, A, H, C, info)
      if (info.ne.0) then
        print *, name, info
        C = 0.d0
        do m = 1,n
          C(m,m) = 1.d0
        enddo
      endif
  
    end subroutine

    ! 直接求解：A * 係数 = RHS，微分値 = H * 係数．
    ! AはLU分解結果で上書きする．
    ! 求解失敗時は従来の単位演算子による代替処理を維持する．
    subroutine solve_ls_derivative(n, A, H, rhs, deriv, name)
      integer, intent(in) :: n
      real(8), intent(inout) :: A(n,n)
      real(8), intent(in) :: H(n,n), rhs(n)
      real(8), intent(out) :: deriv(n)
      character(*), intent(in) :: name
      real(8) :: rhs_mat(n,1), deriv_mat(n,1)

      rhs_mat(:,1) = rhs
      call solve_ls_derivatives(n, 1, A, H, rhs_mat, deriv_mat, name)
      deriv = deriv_mat(:,1)
    end subroutine solve_ls_derivative

    subroutine solve_ls_derivatives(n, nrhs, A, H, rhs, deriv, name)
      integer, intent(in) :: n, nrhs
      real(8), intent(inout) :: A(n,n)
      real(8), intent(in) :: H(n,n), rhs(n,nrhs)
      real(8), intent(out) :: deriv(n,nrhs)
      character(*), intent(in) :: name
      integer :: ipiv(n), info
      real(8) :: coef(n,nrhs)

      coef = rhs
      call dgetrf(n, n, A, n, ipiv, info)
      if (info == 0) call dgetrs('N', n, nrhs, A, n, ipiv, coef, n, info)
      if (info /= 0) then
        print *, name, info
        deriv = rhs
        return
      endif
      call matmat_mul(H, coef, deriv)
    end subroutine solve_ls_derivatives

    subroutine weight_ls(dxyz, wij)
      real(8), intent(in)  :: dxyz(:)
      real(8), intent(out) :: wij
      real(8) :: z, dist, c1
  
      wij=0.d0
      dist = norm2(dxyz)
      z  = dist/h_kernel 
      ! -------------------------3次スプラインカーネル関数---------------------------
if(ndim.eq.3)then
  ! 3次元重み関数
      c1=1.d0/(pi*h_kernel**3)
else
      ! 2次元重み関数
      c1=10.d0/(7.d0*pi*h_kernel**2)
endif
      if(z.ge.0.d0.and.z.le.1.d0) then
        wij = c1*( 1.d0 - (3.d0/2.d0)*z**2 + (3.d0/4.d0)*z**3 )
      else if(z.gt.1.d0.and.z.le.2.d0) then
        wij = c1*( (1.d0/4.d0)*(2-z)**3 )
      endif

    end subroutine

    subroutine weight_ls_uw_phys(dxyz_phys, wij_uw, vel_rel,Pe_i)
      real(8), intent(in)  :: dxyz_phys(:),vel_rel(:)
      real(8), intent(out) :: wij_uw
      real(8), intent(in) :: Pe_i
      real(8) :: z, dist_phys, c1, alp, flow_dot,wij,cs,vn,rn,cs_pos,beta
  
      wij=0.d0
      dist_phys = norm2(dxyz_phys)
      z  = dist_phys/h_kernel 
      ! -------------------------3次スプラインカーネル関数---------------------------
if(ndim.eq.3)then
  ! 3次元重み関数
      c1=1.d0/(pi*h_kernel**3)
else
      ! 2次元重み関数
      c1=10.d0/(7.d0*pi*h_kernel**2)
endif
      if(z.ge.0.d0.and.z.le.1.d0) then
        wij = c1*( 1.d0 - (3.d0/2.d0)*z**2 + (3.d0/4.d0)*z**3 )
      else if(z.gt.1.d0.and.z.le.2.d0) then
        wij = c1*( (1.d0/4.d0)*(2-z)**3 )
      endif
      
      alp = 0.1d0

      flow_dot = dot_product(vel_rel(:), dxyz_phys(:))
      if (flow_dot .le. 0.d0) then
        wij_uw = wij
      else
        wij_uw = alp*wij
      endif
    end subroutine

    subroutine weight_ls_uw_comp(dxyz_comp, dxyz_phys, wij_uw, vel_rel,Pe_i)
      real(8), intent(in)  :: dxyz_comp(:),dxyz_phys(:),vel_rel(:)
      real(8), intent(out) :: wij_uw
      real(8), intent(in) :: Pe_i
      real(8) :: z, dist_phys,dist_comp, c1, alp, flow_dot,wij,cs,cs_pos,vn,rn,beta
  
      wij=0.d0
      dist_phys = norm2(dxyz_phys)
      dist_comp = norm2(dxyz_comp)
      z  = dist_comp/h_kernel 
      ! -------------------------3次スプラインカーネル関数---------------------------
if(ndim.eq.3)then
  ! 3次元重み関数
      c1=1.d0/(pi*h_kernel**3)
else
      ! 2次元重み関数
      c1=10.d0/(7.d0*pi*h_kernel**2)
endif
      if(z.ge.0.d0.and.z.le.1.d0) then
        wij = c1*( 1.d0 - (3.d0/2.d0)*z**2 + (3.d0/4.d0)*z**3 )
      else if(z.gt.1.d0.and.z.le.2.d0) then
        wij = c1*( (1.d0/4.d0)*(2-z)**3 )
      endif

      alp = 0.1d0
      flow_dot = dot_product(vel_rel(:), dxyz_phys(:))
      if (flow_dot .le. 0.d0) then
        wij_uw = wij
      else
        wij_uw = alp*wij
      endif
    end subroutine

    subroutine weight_fac_wall(dxyz, normal, wall_factor)
      real(8), intent(in)  :: dxyz(:),normal(:)
      real(8), intent(out) :: wall_factor
      real(8) :: dist
  
      dist = norm2(dxyz)

      if(dist.gt.0.d0)then
        wall_factor = max(0.d0, dot_product(dxyz,normal)/dist)
      else
        wall_factor = 0.d0
      endif

    end subroutine

end module lssph_kernels
