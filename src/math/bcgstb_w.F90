! MPPDE用ベクトル型BiCGSTABソルバー
! ------------------  ベクトル型BiCGSTABソルバー -------------------------------------
subroutine bicgstab_w(nnp, nnp_ref, nnp_w, b, x, hii, hij, numt, npart, nband, &
                        cgr, cgr0, cgp, cgv, cgt, cgpd, cgs, cgsd,              &
                        zerone, npres, iter, nsurf, num_iter,flag_mppde,flag_switch)

use omp_lib
use glb_scr, only : ndim

implicit none

integer, intent(in)    :: nnp, nnp_ref, nnp_w, nband, nsurf
integer, intent(in)    :: numt(nnp), npart(nband,nnp), npres(nnp_ref)

real(8), intent(inout) :: x(nnp_w), b(nnp_w)
real(8), intent(inout) :: hii(nnp), hij(nband+1,nnp)

integer, intent(out)   :: iter
integer, intent(inout) :: num_iter

integer, intent(in)    :: flag_mppde
integer, intent(inout) :: flag_switch

real(8), intent(out)   :: cgr(nnp_w), cgr0(nnp_w)
real(8), intent(out)   :: cgp(nnp_w), cgv(nnp_w), cgt(nnp_w), cgpd(nnp_w)
real(8), intent(out)   :: cgs(nnp_w), cgsd(nnp_w)
real(8), intent(out)   :: zerone(nnp_w)

integer :: i, d, iw
integer :: mloop, nfre
real(8) :: eps

write(*,*) '  ****  bicgstab_w start!    **** '

if (nnp_w .ne. ndim*nnp) then
  write(*,*) 'ERROR: bicgstab_w: nnp_w must be ndim*nnp'
  write(*,*) 'nnp_w=', nnp_w, ' ndim*nnp=', ndim*nnp
  stop
end if

nfre = 0

!$OMP parallel default(none)                                      &
!$OMP shared(nnp,npres,zerone,b,ndim)                             &
!$OMP private(i,d,iw)                                             &
!$OMP reduction(max:nfre)
!$OMP do
  do i = 1, nnp
    do d = 1, ndim

      iw = ndim*(i-1) + d

      if (npres(i) == 0) then
        zerone(iw) = 0.d0
      else
        zerone(iw) = 1.d0
      end if

      if (zerone(iw) == 1.d0) then
        if (b(iw) /= 0.d0) nfre = 1
      end if

    end do
  end do
!$OMP end do
!$OMP end parallel

  if (nfre == 0) then

  write(*,*) 'source term is zero on active dof -> return x=0'

!$OMP parallel default(none) shared(nnp_w,x) private(iw)
!$OMP do
    do iw = 1, nnp_w
      x(iw) = 0.d0
    end do
!$OMP end do
!$OMP end parallel

    iter = 0
    num_iter = 0
    return

  end if

  eps   = 1.0d-6
  mloop = 1000

  write(*,*) '  now iterating...'

  call bicg_solv_w( eps, mloop, iter, nnp, nnp_w, hii, b,       &
                    cgr, cgr0, cgp, cgv, cgt, cgpd, cgs, cgsd, &
                    x, hij, nband, numt, npart,                 &
                    zerone, npres, num_iter,flag_mppde,flag_switch)

  write(*,*) '  ****  bicgstab_w complete! **** '

end subroutine bicgstab_w

! -------------------------------------------------------------------------------
! 多段Jacobi前処理
! -------------------------------------------------------------------------------
subroutine bic_decomp_w( nnp, nnp_w, hii, z, zd, zerone, &
                         hij, nband, numt, npart, npres, az )

use glb_scr, only : ndim
use mod_geo_mg, only : geo_mg_apply, geo_mg_enabled
implicit none

integer, intent(in) :: nnp, nnp_w, nband
integer, intent(in) :: numt(nnp), npart(nband,nnp), npres(*)
real(8), intent(in) :: hii(nnp), hij(nband+1,nnp)
real(8), intent(in) :: z(nnp_w), zerone(nnp_w)
real(8), intent(out) :: zd(nnp_w), az(nnp_w)

integer :: iw, i, k
real(8) :: dinv
integer, parameter :: njacobi = 5
real(8), parameter :: omega_j = 1.0d0

! 幾何的マルチグリッド前処理（1回のVサイクル）．無効時は従来の多段Jacobi．
if (geo_mg_enabled) then
  call geo_mg_apply(nnp, ndim, z, zd, zerone)
  return
end if

! First stage: zd = D^{-1} z
!$OMP parallel do default(none) &
!$OMP shared(nnp_w,hii,z,zd,zerone,ndim) &
!$OMP private(iw,i,dinv)
do iw = 1, nnp_w
  i = (iw-1)/ndim + 1
  if (hii(i) .ne. 0.d0) then
    dinv = 1.d0/hii(i)
  else
    dinv = 0.d0
  end if
  zd(iw) = z(iw)*dinv*zerone(iw)
end do
!$OMP end parallel do

! Additional stages: zd = zd + omega_j D^{-1}(z - A zd)
do k = 2, njacobi
  call byeqax_w( nnp, nnp_w, hij, zd, az, &
                  nband, numt, npart, npres )

!$OMP parallel do default(none) &
!$OMP shared(nnp_w,hii,z,zd,az,zerone,ndim) &
!$OMP private(iw,i,dinv)
  do iw = 1, nnp_w
    i = (iw-1)/ndim + 1
    if (hii(i) .ne. 0.d0) then
      dinv = 1.d0/hii(i)
    else
      dinv = 0.d0
    end if
    zd(iw) = zerone(iw)*(zd(iw) &
             + omega_j*dinv*(z(iw)-az(iw)))
  end do
!$OMP end parallel do
end do

end subroutine bic_decomp_w

! -------------------------------------------------------------------------------
! ベクトル型BiCGSTAB反復本体
! -------------------------------------------------------------------------------
! -------------------------------------------------------------------------------
! ベクトル型BiCGSTAB反復本体
! -------------------------------------------------------------------------------
subroutine bicg_solv_w( eps, mloop, iter, nnp, nnp_w, hii, b,  &
   r, r0, p, v, t, pd, s, sd, x, hij,    &
   nband, numt, npart, zerone, npres, num_iter,flag_mppde,flag_switch)

use mod_geo_mg, only : geo_mg_update, geo_mg_enabled
implicit none

real(8), external :: bprod_w

real(8), intent(in)    :: eps
integer, intent(in)    :: mloop, nnp, nnp_w, nband
integer, intent(out)   :: iter
integer, intent(inout) :: num_iter

integer, intent(in)    :: flag_mppde
integer, intent(inout) :: flag_switch

real(8), intent(in)    :: hii(nnp)
real(8), intent(in)    :: b(nnp_w)
real(8), intent(inout) :: x(nnp_w)

real(8), intent(out)   :: r(nnp_w), r0(nnp_w)
real(8), intent(out)   :: p(nnp_w), v(nnp_w), t(nnp_w)
real(8), intent(out)   :: pd(nnp_w), s(nnp_w), sd(nnp_w)

real(8), intent(in)    :: hij(nband+1,nnp)
integer, intent(in)    :: numt(nnp), npart(nband,nnp)
integer, intent(in)    :: npres(*)
real(8), intent(in)    :: zerone(nnp_w)

integer :: iw, loop
real(8) :: alpha, beta, omega
real(8) :: rho_old, rho_new
real(8) :: denom, ts, tt
real(8) :: bnorm, resid, err
real(8), parameter :: tiny_bicg = 1.d-300

  iter = 0
  num_iter = 0

  rho_old = 1.d0
  alpha   = 1.d0
  omega   = 1.d0

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,p,pd,r,r0,v,s,sd,t)                           &
!$OMP private(iw)
!$OMP do
  do iw = 1, nnp_w
    p(iw)  = 0.d0
    pd(iw) = 0.d0
    r(iw)  = 0.d0
    r0(iw) = 0.d0
    v(iw)  = 0.d0
    s(iw)  = 0.d0
    sd(iw) = 0.d0
    t(iw)  = 0.d0
  end do
!$OMP end do
!$OMP end parallel

  ! r = b - A*x
  call byeqax_w( nnp, nnp_w, hij, x, r, nband, numt, npart, npres )

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,r,r0,b,zerone)                                &
!$OMP private(iw)
!$OMP do
  do iw = 1, nnp_w
    r(iw)  = zerone(iw)*(b(iw) - r(iw))
    r0(iw) = r(iw)
  end do
!$OMP end do
!$OMP end parallel

  rho_new = bprod_w( nnp_w, r, r0, zerone )
  bnorm   = bprod_w( nnp_w, b, b,  zerone )
  resid   = bprod_w( nnp_w, r, r,  zerone )

  bnorm = dsqrt(bnorm)
  resid = dsqrt(resid)

  if (bnorm .le. tiny_bicg) then
    x(:) = 0.d0
    iter = 0
    num_iter = 0
    return
  end if

  err = resid/bnorm

  ! flag_mppdeが有効な場合，初期誤差が0.1未満なら flag_switch を 1 にする
  if(flag_mppde.eq.1)then
    if(err.lt.1.d-1)then
      flag_switch = 1
    else
      flag_switch = 0  ! 0.1より大きければしっかり解くためにリセット
    endif
  endif

  write(*,'(A,I8,A,1PE12.4)') 'bicgstab_w loop=', 0, ' error=', err

  ! 既に目標精度 (eps = 1.0d-6) に到達している場合
  if (err .lt. eps) then
    iter = 0
    num_iter = 0
    return
  end if

  ! ★ flag_switch が 1 のときは，ループを通らずに初期解（x）をそのまま返して終了
  if (flag_mppde.eq.1 .and. flag_switch.eq.1) then
    write(*,*) '  ****  MPPDE solve skipped (flag_switch = 1)  **** '
    iter = 0
    num_iter = 0
    return
  end if

  ! 幾何的MG前処理の係数を更新（求解を行う場合のみ）
  if (geo_mg_enabled) then
    call geo_mg_update( nnp, nband, hij, numt, npart, npres )
  end if

  rho_old = 1.d0

  do loop = 1, mloop

    rho_new = bprod_w( nnp_w, r0, r, zerone )

    if (.not. (dabs(rho_new) .gt. tiny_bicg .and. rho_new .eq. rho_new)) then
      write(*,*) 'bicgstab_w breakdown: rho invalid. loop=', loop, ' rho=', rho_new
      iter = -1
      num_iter = loop
      return
    end if

    if (.not. (dabs(omega) .gt. tiny_bicg .and. omega .eq. omega)) then
      write(*,*) 'bicgstab_w breakdown: omega invalid. loop=', loop, ' omega=', omega
      iter = -4
      num_iter = loop
      return
    end if

    beta = (rho_new/rho_old)*(alpha/omega)

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,p,r,beta,omega,v,zerone)                      &
!$OMP private(iw)
!$OMP do
    do iw = 1, nnp_w
      p(iw) = zerone(iw)*(r(iw) + beta*(p(iw) - omega*v(iw)))
    end do
!$OMP end do
!$OMP end parallel

    ! pd = M^{-1} p
    call bic_decomp_w( nnp, nnp_w, hii, p, pd, zerone, &
                       hij, nband, numt, npart, npres, v )

    call byeqax_w( nnp, nnp_w, hij, pd, v, nband, numt, npart, npres )

!$OMP parallel default(none) shared(nnp_w,v,zerone) private(iw)
!$OMP do
    do iw = 1, nnp_w
      v(iw) = zerone(iw)*v(iw)
    end do
!$OMP end do
!$OMP end parallel

    denom = bprod_w( nnp_w, r0, v, zerone )

    if (.not. (dabs(denom) .gt. tiny_bicg .and. denom .eq. denom)) then
      write(*,*) 'bicgstab_w breakdown: alpha denominator invalid. loop=', loop, &
      ' denom=', denom
      iter = -2
      num_iter = loop
      return
    end if

    alpha = rho_new/denom

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,s,r,alpha,v,zerone)                           &
!$OMP private(iw)
!$OMP do
    do iw = 1, nnp_w
      s(iw) = zerone(iw)*(r(iw) - alpha*v(iw))
    end do
!$OMP end do
!$OMP end parallel

    resid = bprod_w( nnp_w, s, s, zerone )
    resid = dsqrt(resid)
    err   = resid/bnorm

    if (err .lt. eps) then

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,x,alpha,pd,zerone)                            &
!$OMP private(iw)
!$OMP do
      do iw = 1, nnp_w
        x(iw) = zerone(iw)*(x(iw) + alpha*pd(iw))
      end do
!$OMP end do
!$OMP end parallel

      write(*,'(A,I8,A,1PE12.4,A)') 'bicgstab_w loop=', loop, ' error=', err, ' s-step'
      iter = 0
      num_iter = loop
      return

    end if

    ! sd = M^{-1} s
    call bic_decomp_w( nnp, nnp_w, hii, s, sd, zerone, &
                       hij, nband, numt, npart, npres, t )

    ! t = A*sd
    call byeqax_w( nnp, nnp_w, hij, sd, t, nband, numt, npart, npres )

!$OMP parallel default(none) shared(nnp_w,t,zerone) private(iw)
!$OMP do
    do iw = 1, nnp_w
      t(iw) = zerone(iw)*t(iw)
    end do
!$OMP end do
!$OMP end parallel

    ts = bprod_w( nnp_w, t, s, zerone )
    tt = bprod_w( nnp_w, t, t, zerone )

    if (.not. (dabs(tt) .gt. tiny_bicg .and. tt .eq. tt)) then
      write(*,*) 'bicgstab_w breakdown: omega denominator invalid. loop=', loop, &
      ' tt=', tt
      iter = -3
      num_iter = loop
      return
    end if

    omega = ts/tt

    if (.not. (dabs(omega) .gt. tiny_bicg .and. omega .eq. omega)) then
      write(*,*) 'bicgstab_w breakdown: omega invalid. loop=', loop, &
      ' omega=', omega
      iter = -4
      num_iter = loop
      return
    end if

!$OMP parallel default(none)                                     &
!$OMP shared(nnp_w,x,r,s,pd,sd,t,alpha,omega,zerone)             &
!$OMP private(iw)
!$OMP do
    do iw = 1, nnp_w
      x(iw) = zerone(iw)*(x(iw) + alpha*pd(iw) + omega*sd(iw))
      r(iw) = zerone(iw)*(s(iw) - omega*t(iw))
    end do
!$OMP end do
!$OMP end parallel

    resid = bprod_w( nnp_w, r, r, zerone )
    resid = dsqrt(resid)
    err   = resid/bnorm

    if (err .lt. eps) then
      write(*,'(A,I8,A,1PE12.4)') 'bicgstab_w loop=', loop, ' error=', err
      iter = 0
      num_iter = loop
      return
    end if

    if (mod(loop,10) .eq. 0) then
      write(*,'(A,I8,A,1PE12.4)') 'bicgstab_w loop=', loop, ' error=', err
    end if

    rho_old = rho_new

end do

iter = mloop
num_iter = mloop

end subroutine bicg_solv_w
! -------------------------------------------------------------------------------
! ベクトル未知量の行列積 y = A*x
! 粒子iの成分はx(ndim*(i-1)+1 : ndim*i)に格納する．
! -------------------------------------------------------------------------------
subroutine byeqax_w( nnp, nnp_w, hij, x, y, &
                     nband, numt, npart, npres )

  use glb_scr, only : ndim
  use glb_ary, only : mpn, pnorm
  use mpn_code, only : MPN_FLUID

  implicit none

  integer, intent(in) :: nnp, nnp_w, nband
  integer, intent(in) :: npart(nband,nnp), numt(nnp)
  integer, intent(in) :: npres(*)

  real(8), intent(in)  :: hij(nband+1,nnp)
  real(8), intent(in)  :: x(nnp_w)
  real(8), intent(out) :: y(nnp_w)

  integer :: i, j, k
  integer :: ist, ien
  integer :: kst, ken

  real(8) :: xi(ndim)
  real(8) :: xk(ndim)
  real(8) :: ax(ndim)

  real(8) :: nrm(ndim)
  real(8) :: nmag
  real(8) :: ax_n
  real(8) :: x_n
  real(8) :: diag_i

!$OMP parallel default(none)                                     &
!$OMP shared(nnp,npres,hij,x,y,npart,numt,mpn,pnorm,ndim)             &
!$OMP private(i,j,k,ist,ien,kst,ken,xi,xk,ax,nrm,nmag,ax_n,x_n,diag_i)
!$OMP do
  do i = 1,nnp

    ist = ndim*(i-1) + 1
    ien = ndim*i

    y(ist:ien) = 0.d0

    if(npres(i).eq.0) cycle
    ! ============================================================
    ! 標準の行列ベクトル積
    ! ============================================================
    xi(:) = x(ist:ien)
    diag_i = hij(numt(i)+1,i)
    ax(:) = diag_i*xi(:)
    do j = 1,numt(i)
      k = npart(j,i)
      if(npres(k).eq.0) cycle
      kst = ndim*(k-1) + 1
      ken = ndim*k
      xk(:) = x(kst:ken)
      ax(:) = ax(:) + hij(j,i)*xk(:)
    enddo
    ! ============================================================
    ! 流体粒子
    ! ============================================================
    if(mpn(i).eq.MPN_FLUID)then
      y(ist:ien) = ax(:)
    ! ============================================================
    ! 壁面粒子

    ! Pt(Ax) + aii Pn x
    ! ============================================================
    else
      nrm(:) = pnorm(1:ndim,i)
      nmag = dsqrt(dot_product(nrm,nrm))
      if(nmag.gt.1.d-12)then
        nrm(:) = nrm(:)/nmag
        ax_n = dot_product(ax,nrm)
        x_n  = dot_product(xi,nrm)
        y(ist:ien) =  ax(:)              &
                    - ax_n*nrm(:)        &
                    + diag_i*x_n*nrm(:)
      else
        y(ist:ien) = ax(:)
      endif
    endif
  enddo

!$OMP end do
!$OMP end parallel

  return

end subroutine byeqax_w

! -------------------------------------------------------------------------------
! ベクトルの内積
! -------------------------------------------------------------------------------
function bprod_w( nnp_w, x, y, zerone )

implicit none

integer, intent(in) :: nnp_w
real(8), intent(in) :: x(nnp_w), y(nnp_w), zerone(nnp_w)

integer :: iw
real(8) :: bprod_w
real(8) :: sumloc

sumloc = 0.d0

!$OMP parallel default(none)                      &
!$OMP shared(nnp_w,x,y,zerone)                    &
!$OMP private(iw)                                 &
!$OMP reduction(+:sumloc)
!$OMP do
do iw = 1, nnp_w
  if (zerone(iw) > 0.5d0) then
    sumloc = sumloc + x(iw)*y(iw)
  end if
end do
!$OMP end do
!$OMP end parallel

bprod_w = sumloc

end function bprod_w
