! BiCGSTAB反復ソルバー
! ------------------  陰的計算用線形ソルバー ------------------
subroutine bicgstab(  nnp, nnp_ref, b, x, hii, hij, numt, npart, nband, &
                      cgr, cgr0, cgp, cgv, cgt, cgpd, cgs, cgsd, &
                      zerone, npres, iter, nsurf, num_iter,flag_active )

  use omp_lib
  use mod_bicg_opts

  implicit none

  integer, intent(in)    :: nnp, nnp_ref, nband, nsurf
  integer, intent(in)    :: numt(nnp), npart(nband,nnp),npres(nnp_ref),flag_active(nnp)
  real(8), intent(inout) :: x(nnp_ref), b(nnp)
  real(8), intent(inout) :: hii(nnp), hij(nband+1,nnp)
  integer, intent(out)   :: iter

  ! --- 内部作業配列 -----
  real(8), intent(out)   :: cgr(nnp), cgr0(nnp)
  real(8), intent(out)   :: cgp(nnp), cgv(nnp), cgt(nnp), cgpd(nnp)
  real(8), intent(out)   :: cgs(nnp), cgsd(nnp)
  real(8), intent(out)   :: zerone(nnp_ref)

  integer, intent(inout)   :: num_iter

  ! ----------------------------------------------------------------------
  ! MPI関連情報
  ! 入力：myrank
  ! ----------------------------------------------------------------------
  ! 参照範囲
  ! ist～iend：
  ! b
  ! numt, npart, hii, hij
  ! cgd, cgq, cgr, cgw
  ! npres
  ! ist～iendおよび近傍粒子：
  ! cgp, zerone
  ! x（入力：ist～iend，作業範囲：ist～iendと近傍粒子）
  ! 1～np：

  ! 未使用：

  ! ----------------------------------------------------------------------

  integer  :: i, mloop,nfre
  real(8)   :: eps

    write(*,*) '  ****  bicgstab start!    **** '

! *********** 係数行列Aと右辺bの設定 ******************

! *************  仮引数へのデータ受け渡し *****************************

  nfre = 0

!$OMP parallel default(none)  &
!$OMP shared(nnp,nnp_ref,npres,zerone,b,flag_active) &
!$OMP private(i) &
!$OMP reduction(max:nfre)
!$OMP do
  do i = 1, nnp
    ! 有効自由度のマスク作成（npres==1のみ未知数．0:Dirichlet，2:Neumann壁は除外）
    if (npres(i) /= 1) then
      zerone(i) = 0.d0
    else
      zerone(i) = 1.d0
    end if

    ! “有効自由度”に対して b が非ゼロならフラグを立てる
    if (zerone(i) == 1.d0) then
      if (b(i) /= 0.d0) nfre = 1
    end if
  end do
!$OMP end do
!$OMP end parallel

  if (nfre == 0) then
    write(*,*) 'source term is zero on active dof -> return x=0'
!$OMP parallel default(none) &
!$OMP shared(nnp_ref,x) &
!$OMP private(i)
!$OMP do
    do i = 1, nnp_ref
      x(i) = 0.d0
    end do
!$OMP end do
!$OMP end parallel
    iter = 0
    num_iter = 0
    return
  end if

  if (bicg_deflate) call deflate_vector(b, nnp, zerone)

! ******* 連立一次方程式 A*x=b の求解 **************

  eps   = bicg_eps
  mloop = bicg_mloop

    write(*,*) '  now iterating...'

! ******* 反復ソルバー  ******************************

  call bicg_solv( eps, mloop, iter, nnp, nnp_ref, hii,  b,  &
                  cgr, cgr0, cgp, cgv, cgt, cgpd, cgs, cgsd, x, hij, nband, numt, npart, &
                  zerone, npres, num_iter)

    write(*,*) '  ****  bicgstab complete! **** '

  return
end subroutine bicgstab

! -------------------------------------------------------------------------------

! サブルーチン：bic_decomp
subroutine bic_decomp( nnp, hii, z, zd, zerone)
  use mod_geo_mg, only : geo_mg_apply, geo_mg_enabled
  implicit none

  integer, intent(in)    :: nnp
  real(8), intent(in)    :: hii(nnp), zerone(nnp), z(nnp)
  real(8), intent(out)   :: zd(nnp)

  integer  :: i
  real(8)  :: s3, d

  ! 幾何的マルチグリッド前処理（1回のVサイクル）．無効時は従来の対角スケーリング．
  if (geo_mg_enabled) then
    call geo_mg_apply(nnp, 1, z, zd, zerone)
    return
  end if

!$OMP parallel default(none)  &
!$OMP shared(nnp,hii,zerone,zd,z) &
!$OMP private(i,s3,d)
!$OMP do
  do i = 1, nnp

    s3= hii(i)
    if (zerone(i) <= 0.5d0) then
      zd(i) = 0.d0
      cycle
    end if
  
    if (.not. (dabs(s3) > 1.0d-250 .and. s3 == s3)) then
      write(*,*) 'invalid hii in bic_decomp', i, s3
      zd(i) = 0.d0
    else
      zd(i) = z(i) / s3
    end if
  
  end do
!$OMP end parallel

  return
end subroutine bic_decomp

! -------------------------------------------------------------------------------

! サブルーチン：bicg_solv
subroutine bicg_solv( eps, mloop, iter, nnp, nnp_ref, hii, b, &
                      r, r0, p, v, t, pd, s, sd, x, hij, nband, numt, npart, &
                      zerone,npres,num_iter)

  use mod_bicg_opts, only : bicg_deflate
  use mod_geo_mg, only : geo_mg_update, geo_mg_enabled
  implicit none
  
  real(8), external :: bprod

  real(8), intent(in)    :: eps
  integer, intent(in)    :: mloop, nnp, nnp_ref, nband
  integer, intent(out)   :: iter
  real(8), intent(in)    :: hii(nnp)
  real(8), intent(in)    :: b(nnp)
  real(8), intent(out)   :: p(nnp), pd(nnp), r(nnp), r0(nnp)
  real(8), intent(out)   :: v(nnp), s(nnp), sd(nnp), t(nnp)
  real(8), intent(inout) :: x(nnp_ref)
! ----  hij*zerone -> hij  行列ベクトル積の高速化用
  real(8), intent(inout) :: hij(nband+1,nnp)  ! istからiendまで確保

  integer, intent(in)       :: numt(nnp), npart(nband,nnp),npres(nnp_ref)
  integer, intent(inout)    :: num_iter

  real(8), intent(in)    :: zerone(nnp_ref)

  ! --- 内部作業配列 ----- 行列ベクトル積用
  integer, allocatable :: npart_yeqax(:,:), numt_yeqax(:)

  ! ----------------------------------------------------------------------
  ! MPI関連情報
  ! 入力：myrank
  ! ----------------------------------------------------------------------
  ! 参照範囲
  ! ist～iend：
  ! numt, npart
  ! hii, hij, b, d, p, q, r, w
  ! ist～iendおよび近傍粒子：
  ! x, zerone, npres
  ! 1～np：

  ! ----------------------------------------------------------------------

  real(8)  :: alph, err, beta
  real(8)  :: ts, tt, denom
  real(8)  :: rhoo, rhon, omeg, resid, bnorm
  integer  :: i, loop

  ! --- 行列ベクトル積の高速化用 ---
  integer  :: j, k, jj
  allocate  (numt_yeqax(nnp), npart_yeqax(nband,nnp))  ! istからiendまで確保



! *** 初期化 **********************

  rhoo = 1.d0
  alph = 1.d0
  omeg = 1.d0

!$OMP parallel default(none)  &
!$OMP shared(nnp,p,pd,r,r0,v,s,sd,t) &
!$OMP private(i)
!$OMP do
  do i = 1, nnp
    p(i) = 0.d0
    pd(i) = 0.d0
    r(i) = 0.d0
    r0(i) = 0.d0
    v(i) = 0.d0
    s(i) = 0.d0
    sd(i) = 0.d0
    t(i) = 0.d0
  end do
!$OMP end parallel

! ***** r = b - a*x ************************
  ! 元の係数行列で初期残差を評価．無効列は byeqax 内で除外する．
  call byeqax(nnp, nnp_ref, hij, x, r, nband, &
              numt, npart, npres)

  rhon = 0.d0
  bnorm = 0.d0
  resid = 0.d0

!$OMP parallel default(none)  &
!$OMP shared(nnp,r,b,zerone) &
!$OMP private(i)
!$OMP do
  do i = 1, nnp
    r(i) = zerone(i)*(b(i) - r(i))
  end do
!$OMP end parallel

  if (bicg_deflate) call deflate_vector(r,nnp,zerone)

!$OMP parallel default(none)  &
!$OMP shared(nnp,r0,r) &
!$OMP private(i)
!$OMP do
  do i = 1, nnp
    r0(i) = r(i)
  end do
!$OMP end parallel

  rhon  = bprod( nnp, r, r0, zerone )
  bnorm = bprod( nnp, b, b,  zerone )
  resid = bprod( nnp, r, r,  zerone )

  bnorm = dsqrt(bnorm)
  resid = dsqrt(resid)

  ! 初期残差による収束判定（前処理・反復開始前）
  ! bnorm=0 の場合のみ絶対残差を使用し，0除算を回避する．
  if (bnorm > 0.d0) then
    err = resid / bnorm
  else
    err = resid
  end if

  if (err < eps) then
    write(*,*) '  !!! converged at initial residual !!!', err
    num_iter = 0
    iter = 0
    goto 999
  end if
  write(*,*) 'loop is',loop, 'error',err

  ! 初期残差判定で収束していない場合だけ MG 係数を更新する．
  ! 元の hij の構造を必要とするため，疎行列の詰め替えより先に実行する．
  if (geo_mg_enabled) call geo_mg_update(nnp, nband, hij, numt, npart, npres)

  ! BiCGSTAB 本体で使う疎行列を有効自由度に詰め替える．
!$OMP parallel default(none)  &
!$OMP shared(nnp,numt,npart,npres,npart_yeqax,hij,numt_yeqax,zerone) &
!$OMP private(i,j,k,jj)
!$OMP do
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
!$OMP end parallel

! === 前処理 =============

! ****** p1 = (r,p) ************************

! *****   反復開始  ***************
  do loop=1,mloop

    if (.not. (dabs(rhoo) > 1.0d-250 .and. rhoo == rhoo)) then
      write(*,*) 'BiCGSTAB breakdown: rhoo invalid', loop, rhoo
      iter = -5
      goto 999
    end if
    
    if (.not. (dabs(rhon) > 1.0d-250 .and. rhon == rhon)) then
      write(*,*) 'BiCGSTAB breakdown: rhon invalid', loop, rhon
      iter = -6
      goto 999
    end if
    
    if (.not. (dabs(omeg) > 1.0d-250 .and. omeg == omeg)) then
      write(*,*) 'BiCGSTAB breakdown: omega invalid at beta', loop, omeg
      iter = -7
      goto 999
    end if
    
    beta = (rhon/rhoo)*(alph/omeg)

!$OMP parallel default(none)  &
!$OMP shared(nnp,p,r,beta,omeg,v) &
!$OMP private(i)
!$OMP do
    do i = 1, nnp
      p(i) = r(i) + beta*(p(i)-omeg*v(i))
    enddo
!$OMP end parallel

    call bic_decomp( nnp, hii, p, pd, zerone )
    if (bicg_deflate) call deflate_vector(pd,nnp,zerone)

! ***q = a*p  **** 行列ベクトル積*****
    call byeqax(nnp, nnp_ref, hij, pd, v, nband, &
                numt_yeqax, npart_yeqax, &
                npres )

    if (bicg_deflate) call deflate_vector(v,nnp,zerone)

! ************** alphaの計算  *********

    denom = bprod(nnp, r0, v, zerone)

    ! 全Neumann（平均除去）のときは，分母が不正ならpを残差から作り直して1回だけ再試行する
    if (bicg_deflate .and. .not. (dabs(denom) > 1d-300 .and. denom == denom)) then
      do i = 1, nnp
        p(i) = r(i)
      end do
      call deflate_vector(p, nnp, zerone)
      call bic_decomp( nnp, hii, p, pd, zerone )
      call deflate_vector(pd, nnp, zerone)
      call byeqax( nnp, nnp_ref, hij, pd, v, nband, numt_yeqax, npart_yeqax, npres )
      call deflate_vector(v, nnp, zerone)
      denom = bprod(nnp, r0, v, zerone)
      if (.not. (dabs(denom) > 1d-300 .and. denom == denom)) then
        iter = -1
        goto 999
      end if
    end if

    if (.not. (dabs(denom) > 1.0d-250 .and. denom == denom)) then
      write(*,*) 'BiCGSTAB breakdown: alpha denominator invalid', loop, denom
      iter = -2
      goto 999
    end if

    alph = rhon / denom

!$OMP parallel default(none)  &
!$OMP shared(nnp,s,r,alph,v) &
!$OMP private(i)
!$OMP do
    do i = 1, nnp
      s(i) = r(i) - alph*v(i)
    end do
!$OMP end parallel

    call bic_decomp( nnp, hii, s, sd, zerone)
    if (bicg_deflate) call deflate_vector(sd,nnp,zerone)
    call byeqax(nnp, nnp_ref, hij, sd, t, nband, &
                numt_yeqax, npart_yeqax, &
                npres )
    if (bicg_deflate) call deflate_vector(t,nnp,zerone)
    ts = bprod( nnp, t, s, zerone)
    tt = bprod( nnp, t, t, zerone)

    if (.not. (dabs(tt) > 1.0d-250 .and. tt == tt)) then
      write(*,*) 'BiCGSTAB breakdown: tt invalid', loop, tt
      iter = -3
      goto 999
    end if

    omeg = ts / tt

    if (.not. (dabs(omeg) > 1.0d-250 .and. omeg == omeg)) then
      write(*,*) 'BiCGSTAB breakdown: omega invalid', loop, omeg, ts, tt
      iter = -4
      goto 999
    end if

    rhoo = rhon
    rhon = 0.d0
    resid = 0.d0

!$OMP parallel default(none)  &
!$OMP shared(nnp,x,r,s,pd,sd,t,alph,omeg) &
!$OMP private(i)
!$OMP do
    do i = 1, nnp
      x(i) = x(i) + alph*pd(i) + omeg*sd(i)
      r(i) = s(i) - omeg*t(i)
    end do
!$OMP end parallel

    if (bicg_deflate) then
      call deflate_vector(x, nnp, zerone)
      call deflate_vector(r, nnp, zerone)
    end if
    rhon = bprod( nnp, r0, r, zerone)
    resid = bprod( nnp, r, r, zerone)

    resid = dsqrt(resid)

    if (bnorm > 0.d0) then
      err = resid / bnorm
    else
      err = resid
    end if
    if(loop.eq.1) write(*,*) 'loop is',loop-1, 'error',err

! *** 収束判定  **************
    if (err .lt. eps) then
        write(*,*) 'loop is',loop, 'error',err
        write(*,*) '  !!! converging !!!'
        num_iter = loop 
      iter=0
      goto 999
    end if

      if(mod(loop,10).eq.0) &
        write(*,*) 'loop is',loop, 'error',err

! ****** 反復終了  *****************

  end do

  iter = loop 

  999 continue

  ! --- 行列ベクトル積の高速化用 ---
  deallocate  (numt_yeqax, npart_yeqax)

  return
end subroutine bicg_solv 

! ---------------------------------------------------------------------------------

! サブルーチン：yeqax
  subroutine byeqax( nnp, nnp_ref, hij, x, y, nband, numt, npart, npres)

  implicit none

  integer, intent(in) :: nnp, nnp_ref, nband
  integer, intent(in) :: npart(nband,nnp), numt(nnp),npres(nnp_ref)
  real(8), intent(in) :: hij(nband+1,nnp)  ! istからiendまで確保

  real(8), intent(in) :: x(nnp_ref)
  real(8), intent(inout) :: y(nnp)

  ! ----------------------------------------------------------------------
  ! MPI関連情報
  ! 入力：nproc，myrank
  ! 入力：myrank
  ! ----------------------------------------------------------------------
  ! 参照範囲
  ! ist～iend：
  ! y, npart, numt, hij
  ! ist～iendおよび近傍粒子：
  ! x, npres
  ! 1～np：

  ! ----------------------------------------------------------------------

  integer  :: i, j, k

!$OMP parallel default (none) &
!$OMP shared(nnp,npres,hij,x,y,npart,numt) &
!$OMP private(i,j,k)

!$OMP do
  do i = 1, nnp
    y(i) = 0.d0
    if(npres(i).eq.1)then
      y(i) = hij(numt(i)+1,i) * x(i)
    endif

    do j = 1,numt(i)
      k=npart(j,i)
      if (npres(k) /= 1) cycle
      y(i) = y(i) + hij(j,i) * x(k)
    end do
  end do
!$OMP end parallel

  return
end subroutine byeqax 

! --------------------------------------------------------------------------------------

! 倍精度関数：prod(n, x, y)
function  bprod( nnp, x, y, zerone)

  implicit none
  integer, intent(in) :: nnp
  real(8), intent(in) :: x(nnp), y(nnp), zerone(nnp)

  ! ----------------------------------------------------------------------
  ! 参照範囲
  ! ist～iend：
  ! x, y, zerone
  ! ist～iendおよび近傍粒子：

  ! 1～np：

  ! ----------------------------------------------------------------------
      
  integer  :: i, ierr
  real(8)  :: bprod
  real(8)  :: sumloc

  sumloc = 0.d0
!$OMP parallel default(none) &
!$OMP shared(nnp,x,y,zerone) &
!$OMP private(i) &
!$OMP reduction(+:sumloc)
!$OMP do 
  do i = 1, nnp
    if (zerone(i) > 0.5d0) then
      sumloc = sumloc + x(i)*y(i)
    end if
  end do
!$OMP end do
!$OMP end parallel

  bprod = sumloc

  return
end function bprod

! ---------------------------------------------------------------------------------

! =======================================================================
subroutine deflate_vector(v, n, zerone)
  implicit none

  integer, intent(in) :: n
  real(8), intent(inout) :: v(n)
  real(8), intent(in) :: zerone(n)

  real(8) :: v_sum, v_ave
  integer :: i, n_active

  ! -------------------------------------------------------------------
  ! 1. zeroneが1の要素の合計値と個数を計算 (並列＋reduction)
  ! -------------------------------------------------------------------
  v_sum = 0.0d0
  n_active = 0

!$OMP parallel default(none) &
!$OMP shared(n, v, zerone) &
!$OMP private(i) &
!$OMP reduction(+:v_sum, n_active)
!$OMP do
  do i = 1, n
    if (zerone(i) > 0.5d0) then
      v_sum = v_sum + v(i)
      n_active = n_active + 1
    end if
  end do
!$OMP end do
!$OMP end parallel

  ! -------------------------------------------------------------------
  ! 2. 平均値を計算し，zeroneが1の要素から引く (並列)
  ! -------------------------------------------------------------------
  if (n_active > 0) then
    v_ave = v_sum / dble(n_active)

!$OMP parallel default(none) &
!$OMP shared(n, v, zerone, v_ave) &
!$OMP private(i)
!$OMP do
    do i = 1, n
      if (zerone(i) > 0.5d0) then
        v(i) = v(i) - v_ave
      end if
    end do
!$OMP end do
!$OMP end parallel
  end if

end subroutine deflate_vector
