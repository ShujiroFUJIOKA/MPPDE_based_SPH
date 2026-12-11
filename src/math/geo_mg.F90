! =============================================================================
! 背景セル集約型の幾何的マルチグリッド前処理（MPPDE用ベクトルBiCGSTAB向け）
!
! 前提：計算空間 xyz_comp の近傍トポロジーはステップ間で不変（mk_link_listは1回だけ）．
!       したがって階層・疎構造・Galerkin写像は初回のみ構築し，以後は係数値だけ更新する．
!
! 階層：
!   level 0 : 粒子（各ステップの係数行列 hij をコピーして保持）
!   level 1 : 近傍探索用の背景セル（幅 3dx）．有効粒子を含むセルだけに詰める
!   level l+1 : level l のセルを各方向2個ずつ併合（2x2 / 2x2x2）
!   最粗 : 未知数 NCOARSE_MIN 以下で密行列LU（LAPACK dgetrf/dgetrs）
! 補間：区分定数（粒子→セル）．粗行列は A_c = P^T A P（Galerkin）．
! 平滑：重み付きJacobi．粗格子補正は OVERCORR 倍する（区分定数補間の過小補正の補償）．
! ベクトル未知量は各成分に同じスカラー行列を適用する（MPPDEは壁行を除外しているため成立）．
!
! 使い方：
!   call geo_mg_update(nnp, nband, hij, numt, npart, npres)  ! 係数更新（毎回の求解前に1回）
!   call geo_mg_apply (nnp, ncomp, z, zd, zerone)            ! zd = M^{-1} z（1回のVサイクル）
!   有効自由度は npres==1（MPPDEもPPEも同じ規約）．階層はMPPDEとPPEで共有できる．
! =============================================================================
! 自作BiCGSTAB（bcgstb.F90）の実行時オプション
module mod_bicg_opts
  implicit none
  logical, save :: bicg_deflate = .false.   ! 全Neumann（圧力基準なし）のとき真：平均値を除去する
  real(8), save :: bicg_eps     = 1.0d-6    ! 相対残差の収束判定値（PETScのksp_rtolに合わせる）
  integer, save :: bicg_mloop   = 10000
end module mod_bicg_opts

module mod_geo_mg
  use omp_lib
  implicit none
  private
  public :: geo_mg_update, geo_mg_apply, geo_mg_enabled

  logical, save :: geo_mg_enabled = .true.

  integer, parameter :: MAXLEV      = 16
  integer, parameter :: NCOARSE_MIN = 100
  integer, parameter :: NU_SMOOTH   = 2
  real(8), parameter :: OMEGA_MG    = 0.8d0
  real(8), parameter :: OVERCORR    = 2.0d0

  type level_t
    integer :: n  = 0                       ! 未知数（行）数
    integer :: nb = 0                       ! 1行あたりの最大非対角数
    integer, allocatable :: cnum(:)         ! 非対角数
    integer, allocatable :: cidx(:,:)       ! 非対角の列番号 (nb,n)
    real(8), allocatable :: cdiag(:)        ! 対角
    real(8), allocatable :: cval(:,:)       ! 非対角係数 (nb,n)
    real(8), allocatable :: dinv(:)         ! 対角の逆数
    integer, allocatable :: gi(:,:)         ! 格子整数座標 (3,n)．level>=1のみ
    integer, allocatable :: parent(:)       ! 次レベルの行番号（0は除外）
    integer, allocatable :: gmap(:,:)       ! 非対角j→次レベル行内スロット（0:対角，-1:除外）
    integer, allocatable :: kid_ptr(:)      ! 次レベルの行→このレベルの子（CSR）
    integer, allocatable :: kid(:)
    real(8), allocatable :: x(:,:), b(:,:), r(:,:)   ! (ndim,n)
  end type level_t

  type(level_t), save :: lev(0:MAXLEV)
  integer, save :: nlev     = -1            ! 最粗レベル番号
  integer, save :: nd       = 0             ! 空間次元（作業配列の最大成分数）
  integer, save :: nc_cur   = 1             ! 今回のベクトル成分数（MPPDE: ndim, PPE: 1）
  logical, allocatable, save :: act_ref(:)  ! 階層構築時の有効粒子（npres==1）
  integer, save :: ldim(3,0:MAXLEV) = 1     ! 各レベルの格子寸法
  logical, save :: ready    = .false.

  real(8), allocatable, save :: dense(:,:), btmp(:,:)
  integer, allocatable, save :: ipiv(:)

  external :: dgetrf, dgetrs

contains

! -----------------------------------------------------------------------------
subroutine alloc_level(l, n, nb)
  integer, intent(in) :: l, n, nb

  lev(l)%n  = n
  lev(l)%nb = nb
  if (allocated(lev(l)%cnum))    deallocate(lev(l)%cnum)
  if (allocated(lev(l)%cidx))    deallocate(lev(l)%cidx)
  if (allocated(lev(l)%cdiag))   deallocate(lev(l)%cdiag)
  if (allocated(lev(l)%cval))    deallocate(lev(l)%cval)
  if (allocated(lev(l)%dinv))    deallocate(lev(l)%dinv)
  if (allocated(lev(l)%gi))      deallocate(lev(l)%gi)
  if (allocated(lev(l)%parent))  deallocate(lev(l)%parent)
  if (allocated(lev(l)%gmap))    deallocate(lev(l)%gmap)
  if (allocated(lev(l)%kid_ptr)) deallocate(lev(l)%kid_ptr)
  if (allocated(lev(l)%kid))     deallocate(lev(l)%kid)
  if (allocated(lev(l)%x))       deallocate(lev(l)%x)
  if (allocated(lev(l)%b))       deallocate(lev(l)%b)
  if (allocated(lev(l)%r))       deallocate(lev(l)%r)

  allocate(lev(l)%cnum(n), lev(l)%cidx(nb,n))
  allocate(lev(l)%cdiag(n), lev(l)%cval(nb,n), lev(l)%dinv(n))
  allocate(lev(l)%gi(3,n))
  allocate(lev(l)%x(nd,n), lev(l)%b(nd,n), lev(l)%r(nd,n))

  lev(l)%cnum  = 0
  lev(l)%cidx  = 0
  lev(l)%cdiag = 0.d0
  lev(l)%cval  = 0.d0
  lev(l)%dinv  = 0.d0
  lev(l)%gi    = 1
  lev(l)%x     = 0.d0
  lev(l)%b     = 0.d0
  lev(l)%r     = 0.d0
end subroutine alloc_level

! -----------------------------------------------------------------------------
! level l の parent と level l+1 の疎構造・子リスト・Galerkin写像を作る．
! 前提：lev(l)%parent と lev(l+1)（alloc_level済み）が設定されている．
! -----------------------------------------------------------------------------
subroutine build_transfer(l)
  integer, intent(in) :: l

  integer :: n, nc, nbc, I, J, j1, p, q, m, s
  integer, allocatable :: pos(:)

  n   = lev(l)%n
  nc  = lev(l+1)%n
  nbc = lev(l+1)%nb

  ! 子リスト（計数ソート）
  allocate(lev(l)%kid_ptr(nc+1), lev(l)%kid(n), pos(nc))
  lev(l)%kid_ptr = 0
  do I = 1, n
    p = lev(l)%parent(I)
    if (p > 0) lev(l)%kid_ptr(p+1) = lev(l)%kid_ptr(p+1) + 1
  end do
  lev(l)%kid_ptr(1) = 1
  do p = 1, nc
    lev(l)%kid_ptr(p+1) = lev(l)%kid_ptr(p+1) + lev(l)%kid_ptr(p)
  end do
  pos(1:nc) = lev(l)%kid_ptr(1:nc)
  lev(l)%kid = 0
  do I = 1, n
    p = lev(l)%parent(I)
    if (p > 0) then
      lev(l)%kid(pos(p)) = I
      pos(p) = pos(p) + 1
    end if
  end do
  deallocate(pos)

  ! 粗行列の疎構造とGalerkin写像
  allocate(lev(l)%gmap(lev(l)%nb, n))
  lev(l)%gmap = -1
  lev(l+1)%cnum = 0
  do I = 1, n
    p = lev(l)%parent(I)
    if (p == 0) cycle
    do j1 = 1, lev(l)%cnum(I)
      J = lev(l)%cidx(j1,I)
      q = lev(l)%parent(J)
      if (q == 0) cycle
      if (q == p) then
        lev(l)%gmap(j1,I) = 0
      else
        s = 0
        do m = 1, lev(l+1)%cnum(p)
          if (lev(l+1)%cidx(m,p) == q) then
            s = m
            exit
          end if
        end do
        if (s == 0) then
          if (lev(l+1)%cnum(p) >= nbc) then
            write(*,*) 'geo_mg: coarse stencil exceeds', nbc, ' at level', l+1
            error stop
          end if
          lev(l+1)%cnum(p) = lev(l+1)%cnum(p) + 1
          lev(l+1)%cidx(lev(l+1)%cnum(p),p) = q
          s = lev(l+1)%cnum(p)
        end if
        lev(l)%gmap(j1,I) = s
      end if
    end do
  end do
end subroutine build_transfer

! -----------------------------------------------------------------------------
! level l (>=1) のセルを各方向2個ずつ併合し，parent と level l+1 を作る．
! 縮約できない場合は ok=.false.
! -----------------------------------------------------------------------------
subroutine coarsen_grid(l, nbc, ok)
  integer, intent(in)  :: l, nbc
  logical, intent(out) :: ok

  integer :: I, d, n, nc, ncell, lin, g(3), ln(3)
  integer, allocatable :: cid(:), par(:)

  n  = lev(l)%n
  ln = 1
  do d = 1, nd
    ln(d) = (ldim(d,l)-1)/2 + 1
  end do
  ncell = ln(1)*ln(2)*ln(3)

  allocate(cid(ncell), par(n))
  cid = 0
  do I = 1, n
    g = 1
    do d = 1, nd
      g(d) = (lev(l)%gi(d,I)-1)/2 + 1
    end do
    lin = g(1) + ln(1)*(g(2)-1) + ln(1)*ln(2)*(g(3)-1)
    cid(lin) = -1
  end do
  nc = 0
  do lin = 1, ncell
    if (cid(lin) == -1) then
      nc = nc + 1
      cid(lin) = nc
    end if
  end do

  if (nc >= n) then
    ok = .false.
    deallocate(cid, par)
    return
  end if
  ok = .true.

  call alloc_level(l+1, nc, nbc)
  ldim(:,l+1) = ln(:)
  do I = 1, n
    g = 1
    do d = 1, nd
      g(d) = (lev(l)%gi(d,I)-1)/2 + 1
    end do
    lin = g(1) + ln(1)*(g(2)-1) + ln(1)*ln(2)*(g(3)-1)
    par(I) = cid(lin)
    lev(l+1)%gi(:,cid(lin)) = g(:)
  end do

  if (allocated(lev(l)%parent)) deallocate(lev(l)%parent)
  allocate(lev(l)%parent(n))
  lev(l)%parent = par
  deallocate(cid, par)
end subroutine coarsen_grid

! -----------------------------------------------------------------------------
! 初回のみ：階層と疎構造を構築する．
! -----------------------------------------------------------------------------
subroutine geo_mg_setup(nnp, nband, numt, npart, npres)
  use glb_scr,  only : ndim
  use glb_link, only : cell_no_ip, nc1, nc2, nc3, ncel

  integer, intent(in) :: nnp, nband
  integer, intent(in) :: numt(nnp), npart(nband,nnp), npres(*)

  integer :: i, c, n1, l, nbc
  logical :: ok
  integer, allocatable :: cid(:)

  nd  = ndim
  nbc = 3**nd - 1

  ! level 0：粒子
  call alloc_level(0, nnp, nband)
  lev(0)%cnum(:)   = numt(1:nnp)
  lev(0)%cidx(:,:) = npart(1:nband,1:nnp)

  ! 有効粒子を含む背景セルだけを level 1 の行にする
  allocate(cid(ncel))
  cid = 0
  do i = 1, nnp
    if (npres(i) == 1) cid(cell_no_ip(i)) = -1
  end do
  n1 = 0
  do c = 1, ncel
    if (cid(c) == -1) then
      n1 = n1 + 1
      cid(c) = n1
    end if
  end do

  allocate(lev(0)%parent(nnp))
  lev(0)%parent = 0
  do i = 1, nnp
    if (npres(i) == 1) lev(0)%parent(i) = cid(cell_no_ip(i))
  end do

  call alloc_level(1, n1, nbc)
  ldim(:,1) = 1
  ldim(1,1) = nc1
  ldim(2,1) = nc2
  if (nd == 3) ldim(3,1) = nc3
  do c = 1, ncel
    if (cid(c) > 0) then
      lev(1)%gi(1,cid(c)) = mod(c-1,nc1) + 1
      lev(1)%gi(2,cid(c)) = mod((c-1)/nc1,nc2) + 1
      if (nd == 3) lev(1)%gi(3,cid(c)) = (c-1)/(nc1*nc2) + 1
    end if
  end do
  deallocate(cid)

  if (allocated(act_ref)) deallocate(act_ref)
  allocate(act_ref(nnp))
  do i = 1, nnp
    act_ref(i) = (npres(i) == 1)
  end do

  call build_transfer(0)

  ! level 1 以降：2x2(x2) 併合
  l = 1
  do
    if (lev(l)%n <= NCOARSE_MIN .or. l >= MAXLEV-1) exit
    call coarsen_grid(l, nbc, ok)
    if (.not. ok) exit
    call build_transfer(l)
    l = l + 1
  end do
  nlev = l

  if (allocated(dense)) deallocate(dense)
  if (allocated(btmp))  deallocate(btmp)
  if (allocated(ipiv))  deallocate(ipiv)
  allocate(dense(lev(nlev)%n,lev(nlev)%n), btmp(lev(nlev)%n,nd), ipiv(lev(nlev)%n))

  write(*,'(A,I0,A)') 'geo_mg: setup done, levels = ', nlev+1, ' (size per level below)'
  write(*,'(A,16(1X,I0))') 'geo_mg: n =', (lev(l)%n, l=0,nlev)

  ready = .true.
end subroutine geo_mg_setup

! -----------------------------------------------------------------------------
! 係数値の更新（毎回の求解前に1回呼ぶ）．
! 近傍トポロジー（numt, npart, npres）は不変であること．
! -----------------------------------------------------------------------------
subroutine geo_mg_update(nnp, nband, hij, numt, npart, npres)
  integer, intent(in) :: nnp, nband
  real(8), intent(in) :: hij(nband+1,nnp)
  integer, intent(in) :: numt(nnp), npart(nband,nnp)
  integer, intent(in) :: npres(*)

  integer :: i, j, k, l, nchg

  if (.not. ready) call geo_mg_setup(nnp, nband, numt, npart, npres)

  ! トポロジーと有効粒子集合が不変であることの簡易検査
  nchg = 0
!$OMP parallel do default(shared) private(i) reduction(+:nchg)
  do i = 1, nnp
    if (numt(i) /= lev(0)%cnum(i)) nchg = nchg + 1
    if ((npres(i) == 1) .neqv. act_ref(i)) nchg = nchg + 1
  end do
!$OMP end parallel do
  if (nchg > 0) then
    write(*,*) 'geo_mg: neighbour topology or active set changed. Hierarchy must be rebuilt.'
    error stop
  end if

  ! level 0 の係数（有効＝npres==1．無効行・無効列は0にする）
!$OMP parallel do default(shared) private(i,j,k)
  do i = 1, nnp
    if (npres(i) /= 1) then
      lev(0)%cdiag(i) = 0.d0
      lev(0)%cval(:,i) = 0.d0
      lev(0)%dinv(i)  = 0.d0
    else
      lev(0)%cdiag(i) = hij(numt(i)+1,i)
      lev(0)%cval(:,i) = 0.d0
      do j = 1, numt(i)
        k = npart(j,i)
        if (npres(k) == 1) lev(0)%cval(j,i) = hij(j,i)
      end do
      if (lev(0)%cdiag(i) /= 0.d0) then
        lev(0)%dinv(i) = 1.d0/lev(0)%cdiag(i)
      else
        lev(0)%dinv(i) = 0.d0
      end if
    end if
  end do
!$OMP end parallel do

  do l = 0, nlev-1
    call galerkin(l)
  end do

  call factor_coarsest()
end subroutine geo_mg_update

! -----------------------------------------------------------------------------
! A_{l+1} = P^T A_l P（区分定数P）．粗い行ごとに子を集計するので競合しない．
! -----------------------------------------------------------------------------
subroutine galerkin(l)
  integer, intent(in) :: l
  integer :: P, m, I, j, s, nc

  nc = lev(l+1)%n
!$OMP parallel do default(shared) private(P,m,I,j,s)
  do P = 1, nc
    lev(l+1)%cdiag(P)  = 0.d0
    lev(l+1)%cval(:,P) = 0.d0
    do m = lev(l)%kid_ptr(P), lev(l)%kid_ptr(P+1)-1
      I = lev(l)%kid(m)
      lev(l+1)%cdiag(P) = lev(l+1)%cdiag(P) + lev(l)%cdiag(I)
      do j = 1, lev(l)%cnum(I)
        s = lev(l)%gmap(j,I)
        if (s < 0) cycle
        if (s == 0) then
          lev(l+1)%cdiag(P) = lev(l+1)%cdiag(P) + lev(l)%cval(j,I)
        else
          lev(l+1)%cval(s,P) = lev(l+1)%cval(s,P) + lev(l)%cval(j,I)
        end if
      end do
    end do
    if (lev(l+1)%cdiag(P) /= 0.d0) then
      lev(l+1)%dinv(P) = 1.d0/lev(l+1)%cdiag(P)
    else
      lev(l+1)%dinv(P) = 0.d0
    end if
  end do
!$OMP end parallel do
end subroutine galerkin

subroutine factor_coarsest()
  integer :: I, j, n, info
  real(8) :: dmax, smax, rs
  logical, save :: warned = .false.

  n = lev(nlev)%n
  dense = 0.d0
  dmax = 0.d0
  smax = 0.d0
  do I = 1, n
    dense(I,I) = lev(nlev)%cdiag(I)
    rs = lev(nlev)%cdiag(I)
    dmax = max(dmax, abs(lev(nlev)%cdiag(I)))
    do j = 1, lev(nlev)%cnum(I)
      dense(I,lev(nlev)%cidx(j,I)) = dense(I,lev(nlev)%cidx(j,I)) + lev(nlev)%cval(j,I)
      rs = rs + lev(nlev)%cval(j,I)
    end do
    smax = max(smax, abs(rs))
  end do

  ! 全Neumann（行和がほぼ0）なら最粗行列は特異．対角に小さなシフトを加える（前処理のみ）．
  if (dmax > 0.d0 .and. smax <= 1.d-8*dmax) then
    do I = 1, n
      dense(I,I) = dense(I,I) + 1.d-3*dmax
    end do
    if (.not. warned) then
      write(*,*) 'geo_mg: coarsest matrix is singular (all-Neumann); diagonal shift 1e-3 applied'
      warned = .true.
    end if
  end if
  call dgetrf(n, n, dense, n, ipiv, info)
  if (info /= 0) then
    write(*,*) 'geo_mg: coarsest LU failed, info =', info
    error stop
  end if
end subroutine factor_coarsest

! -----------------------------------------------------------------------------
! r = b - A x
! -----------------------------------------------------------------------------
subroutine residual(l)
  integer, intent(in) :: l
  integer :: I, j, nc
  real(8) :: acc(nd)

  nc = nc_cur
!$OMP parallel do default(shared) private(I,j,acc)
  do I = 1, lev(l)%n
    acc(1:nc) = lev(l)%cdiag(I)*lev(l)%x(1:nc,I)
    do j = 1, lev(l)%cnum(I)
      acc(1:nc) = acc(1:nc) + lev(l)%cval(j,I)*lev(l)%x(1:nc,lev(l)%cidx(j,I))
    end do
    lev(l)%r(1:nc,I) = lev(l)%b(1:nc,I) - acc(1:nc)
  end do
!$OMP end parallel do
end subroutine residual

subroutine jacobi_update(l)
  integer, intent(in) :: l
  integer :: I, nc

  nc = nc_cur
!$OMP parallel do default(shared) private(I)
  do I = 1, lev(l)%n
    lev(l)%x(1:nc,I) = lev(l)%x(1:nc,I) + OMEGA_MG*lev(l)%dinv(I)*lev(l)%r(1:nc,I)
  end do
!$OMP end parallel do
end subroutine jacobi_update

recursive subroutine vcycle(l)
  integer, intent(in) :: l
  integer :: I, P, m, k, n, nc

  nc = nc_cur
  if (l == nlev) then
    n = lev(l)%n
    do I = 1, n
      btmp(I,1:nc) = lev(l)%b(1:nc,I)
    end do
    call dgetrs('N', n, nc, dense, n, ipiv, btmp, n, k)
    do I = 1, n
      lev(l)%x(1:nc,I) = btmp(I,1:nc)
    end do
    return
  end if

  ! 前平滑（初期解0から）
!$OMP parallel do default(shared) private(I)
  do I = 1, lev(l)%n
    lev(l)%x(1:nc,I) = OMEGA_MG*lev(l)%dinv(I)*lev(l)%b(1:nc,I)
  end do
!$OMP end parallel do
  do k = 2, NU_SMOOTH
    call residual(l)
    call jacobi_update(l)
  end do

  ! 残差の制限
  call residual(l)
!$OMP parallel do default(shared) private(P,m)
  do P = 1, lev(l+1)%n
    lev(l+1)%b(1:nc,P) = 0.d0
    do m = lev(l)%kid_ptr(P), lev(l)%kid_ptr(P+1)-1
      lev(l+1)%b(1:nc,P) = lev(l+1)%b(1:nc,P) + lev(l)%r(1:nc,lev(l)%kid(m))
    end do
  end do
!$OMP end parallel do

  call vcycle(l+1)

  ! 補間（過補正）
!$OMP parallel do default(shared) private(I)
  do I = 1, lev(l)%n
    if (lev(l)%parent(I) > 0) then
      lev(l)%x(1:nc,I) = lev(l)%x(1:nc,I) + OVERCORR*lev(l+1)%x(1:nc,lev(l)%parent(I))
    end if
  end do
!$OMP end parallel do

  ! 後平滑
  do k = 1, NU_SMOOTH
    call residual(l)
    call jacobi_update(l)
  end do
end subroutine vcycle

! -----------------------------------------------------------------------------
! zd = M^{-1} z（1回のVサイクル，固定の線形作用素）
! z, zd は ndim*(i-1)+d の並び．zerone は無効自由度で0．
! -----------------------------------------------------------------------------
subroutine geo_mg_apply(nnp, ncomp, z, zd, zerone)
  integer, intent(in)  :: nnp, ncomp
  real(8), intent(in)  :: z(*), zerone(*)
  real(8), intent(out) :: zd(*)

  integer :: i, d, iw

  if (ncomp < 1 .or. ncomp > nd) then
    write(*,*) 'geo_mg_apply: invalid ncomp =', ncomp
    error stop
  end if
  nc_cur = ncomp

!$OMP parallel do default(shared) private(i,d,iw)
  do i = 1, nnp
    do d = 1, ncomp
      iw = ncomp*(i-1) + d
      lev(0)%b(d,i) = z(iw)*zerone(iw)
    end do
  end do
!$OMP end parallel do

  call vcycle(0)

!$OMP parallel do default(shared) private(i,d,iw)
  do i = 1, nnp
    do d = 1, ncomp
      iw = ncomp*(i-1) + d
      zd(iw) = lev(0)%x(d,i)*zerone(iw)
    end do
  end do
!$OMP end parallel do
end subroutine geo_mg_apply

end module mod_geo_mg
