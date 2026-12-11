! 不完全Cholesky前処理付き共役勾配法
! ------------------  陰的計算用線形ソルバー ------------------
subroutine iccg( nnp, nnp_ref, nband,     &
                 b, x, hii, hij,          &
                 numt, npart,             &
                 cgd, cgp, cgq, cgr, cgw,  &
                 zerone, npres, iter, nsurf, mpn, flagw, MPN_BOX)

  implicit none

  integer, intent(in)    :: nnp, nnp_ref, nband
  real(8), intent(inout) :: b(nnp)
  real(8), intent(inout) :: x(nnp_ref)  ! 入力範囲：1～nnp，作業範囲：1～nnp_ref
  real(8), intent(in)    :: hii(nnp)
  real(8), intent(inout) :: hij(nband+1,nnp)
  integer, intent(in)    :: numt(nnp)
  integer, intent(in)    :: npart(nband,nnp)
  integer, intent(in)    :: npres(nnp_ref)
  integer, intent(in)    :: flagw(nnp), mpn(nnp)
  integer, intent(out)   :: iter
  integer, intent(in)    :: nsurf,MPN_BOX
  ! --- 内部作業配列 -----
  real(8), intent(out)   :: cgd(nnp)
  real(8), intent(out)   :: cgp(nnp_ref)
  real(8), intent(out)   :: cgq(nnp), cgr(nnp), cgw(nnp)
  real(8), intent(out)   :: zerone(nnp_ref)

  integer  :: i, mloop, nfre
  real(8)   :: eps

    write(*,*) '===================='
    write(*,*) '      iccg start !  '
    write(*,*) '===================='
    write(*,*) ' '

! *********** 係数行列Aと右辺bの設定 ******************

! *************  仮引数へのデータ受け渡し *****************************

  nfre=0

  do i = 1, nnp
    if(b(i).ne.0.d0) nfre=1
    if(npres(i).eq.0) then
      zerone(i)=0.d0
    else if(flagw(i).eq.0) then
      zerone(i)=0.d0
    else
      zerone(i)=1.d0
    endif
  end do

  if(nfre.eq.0) then
    WRITE(*,*) 'sorce term may be zero'
  endif

! ***********************************************

! ******* 不完全Cholesky分解  ************************

  call ic_decomp( nnp, hii, cgd, zerone )

! ******* 連立一次方程式 A*x=b の求解 **************

  eps   = 1.0d-5
  mloop = 10000
    write(*,*) '  now iterating...'

! ******* 解の初期値設定 *************************
  do i = 1, nnp
    x(i) = x(i)*cgd(i)*zerone(i)
  end do

! ******* 反復ソルバー  ******************************

  call iccg_solv( eps, mloop, iter,    &
                  nnp, nnp_ref, nband, &
                  hij,                 &
                  b, cgd, cgp, cgq, cgr, cgw, x, &
                  numt, npart, zerone, npres )

    write(*,*) '===================='
    write(*,*) '   iccg  complete ! '
    write(*,*) '===================='

  return
end subroutine iccg

! -------------------------------------------------------------------------------

! サブルーチン：ic_decomp
subroutine ic_decomp( nnp, hii, d, zerone )
  implicit none

  integer, intent(in)  :: nnp
  real(8), intent(in)  :: hii(nnp), zerone(nnp)
  real(8), intent(out) :: d(nnp)

  integer  :: i
  real(8)  :: s3

  do i = 1, nnp
    s3= hii(i)
    if (s3.eq.0.d0) then
      if(zerone(i).eq.0.d0)then
        d(i)=1.d0
      else
        d(i)=0.d0
      endif
    else
      d(i) = 1.d0/hii(i)
    end if
  end do

  return
end subroutine ic_decomp

! -------------------------------------------------------------------------------

! サブルーチン：iccg_solv
subroutine iccg_solv( eps, mloop, iter,       &
                       nnp, nnp_ref, nband,   &
                       hij,              &
                       b, d, p, q, r, w, x,   &
                       numt, npart, zerone, npres)
  implicit none
  
  real(8), intent(in)    :: eps
  integer, intent(in)    :: mloop
  integer, intent(out)   :: iter
  integer, intent(in)    :: nnp, nnp_ref, nband
! ----  hij*zerone -> hij  行列ベクトル積の高速化用
  real(8), intent(inout) :: hij(nband+1,nnp)
  real(8), intent(in)    :: b(nnp), d(nnp)
  real(8), intent(out)   :: p(nnp_ref), q(nnp), r(nnp), w(nnp)
  real(8), intent(inout) :: x(nnp_ref)

  integer, intent(in)    :: numt(nnp)
  integer, intent(in)    :: npart(nband,nnp)
  real(8), intent(in)    :: zerone(nnp_ref)
  integer, intent(in)    :: npres(nnp_ref)

  ! --- 内部作業配列 ----- 行列ベクトル積用
  integer, allocatable :: npart_yeqax(:,:), numt_yeqax(:)

  real(8)  :: p1, p2, tol1, tol2, s1, alpha, err, betacg
  integer  :: i, loop
  integer  :: j, k, jj

  real(8), external :: prod

  ! --- 行列ベクトル積の高速化用 ---
  ! 圧縮および hij*zerone->hij
  allocate  (numt_yeqax(nnp), npart_yeqax(nband,nnp))

  do i = 1, nnp
    jj = 0
    do j= 1, numt(i)
      k = npart(j,i)
      if( npres(k).eq.1 ) then
        jj = jj + 1
        npart_yeqax(jj,i) = npart(j,i)
        hij(jj,i)         = hij(j,i)*zerone(k)
      endif
    end do
    numt_yeqax(i) = jj
    if( npres(i).eq.1 ) then
      hij(jj+1,i) = hij(numt(i)+1,i)*zerone(i)
    endif
  end do

! *** 初期化 **********************
  do i = 1, nnp
    p(i) = 0.d0
    q(i) = 0.d0
    r(i) = 0.d0
    w(i) = 0.d0
  end do

! ***** r = b - a*x ************************

  call yeqax( nnp, nnp_ref, nband,     &
              hij, x, w,               &
              numt_yeqax, npart_yeqax, &
              npres )

  do i = 1, nnp
    r(i) = zerone(i)*(b(i) - w(i))
  end do

! **** q = (ldl^t)^(-1)*r (前進・後退代入) *****
! === 前処理 =============

  call fwdback( nnp, d, r, q, w )

! ****** p = q *****************************
  do i = 1, nnp
    q(i) = q(i) * zerone(i)
    p(i) = q(i) 
  end do

! ****** p1 = (r,p) ************************
  p1 = prod( nnp, r, p, zerone )

  tol1 = prod( nnp, b, b, zerone )

! *****   反復開始  ***************

  do loop=1,mloop

! ***q = a*p  **** 行列ベクトル積*****
    call yeqax( nnp, nnp_ref, nband,     &
                hij, p, q,               &
                numt_yeqax, npart_yeqax, &
                npres )

! ************** alphaの計算  *********
    s1 = prod( nnp, p, q, zerone )

    alpha = p1/s1

! *************** x = x + alpha*p ************
! *************** r = r - alpha*q ************
    do i = 1, nnp
      x(i) = (x(i) + alpha*p(i))*zerone(i)
      r(i) = (r(i) - alpha*q(i))*zerone(i)
    end do

    tol2 = prod( nnp, r, r, zerone )
    err = sqrt(tol2/tol1)

! *** 収束判定  **************
    if (err .lt. eps) then
        write(*,*) '  !!! converging !!!'
      iter=0
      goto 999
    end if

      if(mod(loop,10).eq.0) &
        write(*,*) 'loop is',loop, 'error',err

! ******* q = (ldl^t)^(-1)*r (前進・後退代入) ******
! === 前処理 =============
      
    call fwdback( nnp, d, r, q, w )

! ****** betaの計算 ******************
! ******************* p2 = (r,q)  **********
    p2 = prod( nnp, r, q, zerone )
    betacg = p2/p1
    p1 = p2

! ******* p = q + beta*p  ******************
    do i = 1, nnp
      p(i) = (q(i) + betacg*p(i))*zerone(i)
    end do

! ****** 反復終了  *****************

  end do

  iter = loop 
       
 999 continue

      ! --- 行列ベクトル積の高速化用 ---
  deallocate  (numt_yeqax, npart_yeqax)

  return
end subroutine iccg_solv 

! ---------------------------------------------------------------------------------

! サブルーチン：yeqax
subroutine yeqax( nnp, nnp_ref, nband, hij, x, y, numt, npart, npres )

!$ use omp_lib
  implicit none

  integer, intent(in)    :: nnp
  integer, intent(in)    :: nnp_ref
  integer, intent(in)    :: nband
  real(8), intent(in)    :: hij(nband+1,nnp)
  real(8), intent(in)    :: x(nnp_ref)
  real(8), intent(inout) :: y(nnp)
  integer, intent(in)    :: numt(nnp)
  integer, intent(in)    :: npart(nband,nnp)
  integer, intent(in)    :: npres(nnp_ref)

  integer  :: i, j, k

!$OMP parallel default (none) &
!$OMP shared(nnp,npres,hij,x,y,npart,numt) &
!$OMP private(i,j,k)
!$OMP do
  do i = 1, nnp
    if(npres(i).eq.1)then
      y(i) = hij(numt(i)+1,i) * x(i)
    endif

    do j=1,numt(i)
      k=npart(j,i)
      y(i) = y(i) + hij(j,i) * x(k)
    end do
  end do
!$OMP end parallel
   
  return
end subroutine yeqax 

! --------------------------------------------------------------------------------------

! サブルーチン：fwdback
 subroutine fwdback( nnp, d, x, y, w )
  implicit none

  integer, intent(in)  :: nnp
  real(8), intent(in)  :: d(nnp), x(nnp)
  real(8), intent(out) :: y(nnp), w(nnp)

  integer  :: i

! **************** 前進代入 (w = d*(x - a*w)) ********************************
  ! xをwにコピー
  do i = 1, nnp
    w(i) = x(i)
    y(i) = x(i) * d(i)
  end do
! **************** 後退代入 (y = w - d*a*y)  **********************************

  return
end subroutine fwdback

! 倍精度関数：prod(n, x, y)
function  prod( nnp, x, y, zerone )
 
  implicit none
  integer, intent(in) :: nnp
  real(8), intent(in) :: x(nnp), y(nnp), zerone(nnp)

  integer  :: i, ierr
  real(8)  :: prod
  real(8)  :: prod_tmp

  prod = 0.d0
  prod_tmp = 0.d0

  do i = 1, nnp
    prod = prod + x(i)*y(i)*zerone(i)
  end do

  return
end function prod

! ---------------------------------------------------------------------------------
