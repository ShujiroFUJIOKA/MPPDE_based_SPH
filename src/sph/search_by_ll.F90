! 計算空間における近傍粒子探索
module mod_sph_search_by_ll
  implicit none
  private
  public :: search_by_ll
contains
subroutine search_by_ll ( n_neighbor_out, neighbor_id_out )

  use glb_scr
  use glb_ary
  use glb_link

  implicit none

  integer, intent(out)   :: n_neighbor_out(n_particle)
  integer, intent(out)   :: neighbor_id_out(max_neighbor,n_particle)
  integer :: ip, jp, k
  integer :: ic1, ic2, ic3
  integer :: jc1, jc2, jc3
  integer :: kc1, kc2, kc3
  integer :: icel, jcel
  integer :: kc1_0, kc2_0, kc3_0
  integer :: kc1_n, kc2_n, kc3_n
  integer :: target_id(9),i,j
  real*8  :: dist_comp

  n_neighbor_out(:)     = 0

!$OMP parallel default(none) &
!$OMP shared(n_particle_input, xyz_comp, n_neighbor_out, neighbor_id_out, h_length) &
!$OMP shared(cell_no_ip, ip_no_cell) &
!$OMP shared(np_ic, ipst_ic_l) &
!$OMP shared(nc1, nc2, nc3,ndim) &
!$OMP private(ip, jp, dist_comp, k)&
!$OMP private(ic1, ic2, ic3, icel) &
!$OMP private(jc1, jc2, jc3, jcel) &
!$OMP private(kc1, kc2, kc3) &
!$OMP private(kc1_0, kc2_0, kc3_0) &
!$OMP private(kc1_n, kc2_n, kc3_n)

!$OMP do
  do ip = 1, n_particle_input  ! 粒子ループ
    icel = cell_no_ip(ip)
    ic1  = mod((icel-1), nc1) + 1
    ic2  = mod((icel-1)/nc1, nc2) + 1
    kc1_0=-1 ; kc1_n=+1  ! セル探索のx方向範囲
    kc2_0=-1 ; kc2_n=+1  ! セル探索のy方向範囲
    if(ndim.eq.3)then
      ic3  = (icel-1)/(nc1*nc2) + 1
      kc3_0=-1 ; kc3_n=+1  ! セル探索のz方向範囲
    endif

    if (ic1.eq.1)   kc1_0=0
    if (ic1.eq.nc1) kc1_n=0
    if (ic2.eq.1)   kc2_0=0
    if (ic2.eq.nc2) kc2_n=0
    if(ndim.eq.3)then
      if (ic3.eq.1)   kc3_0=0
      if (ic3.eq.nc3) kc3_n=0
      ! 周囲27セルの探索
      do kc3=kc3_0,kc3_n
        do kc2=kc2_0,kc2_n
          do kc1=kc1_0,kc1_n
            jc1 = ic1 + kc1
            jc2 = ic2 + kc2
            jc3 = ic3 + kc3
            jcel = (nc1*nc2)*(jc3-1) + (nc1)*(jc2-1) + jc1
            do k = ipst_ic_l(jcel), ipst_ic_l(jcel)+np_ic(jcel)-1  ! セル内粒子
              jp = ip_no_cell(k)
              if( ip .eq. jp ) cycle
              dist_comp =   (        (xyz_comp(1,ip) - xyz_comp(1,jp)) ** 2 &
                            + (xyz_comp(2,ip) - xyz_comp(2,jp)) ** 2 &
                            + (xyz_comp(3,ip) - xyz_comp(3,jp)) ** 2   )
              dist_comp = dsqrt(dist_comp)
              if( dist_comp .lt. 2.d0*h_length )then
                n_neighbor_out(ip)= n_neighbor_out(ip) + 1
                neighbor_id_out(n_neighbor_out(ip),ip) = jp
              endif
            enddo
          enddo
        enddo
      enddo

    else
      ! 周囲9セルの探索
      do kc2=kc2_0,kc2_n
        do kc1=kc1_0,kc1_n
          jc1 = ic1 + kc1
          jc2 = ic2 + kc2
          jcel =  (nc1)*(jc2-1) + jc1
          do k = ipst_ic_l(jcel), ipst_ic_l(jcel)+np_ic(jcel)-1  ! セル内粒子
            jp = ip_no_cell(k)
            if( ip .eq. jp ) cycle
            dist_comp =   (        (xyz_comp(1,ip) - xyz_comp(1,jp)) ** 2 &
                          + (xyz_comp(2,ip) - xyz_comp(2,jp)) ** 2 )
            dist_comp = dsqrt(dist_comp)

            if( dist_comp .lt. 2.d0*h_length)then
              n_neighbor_out(ip)= n_neighbor_out(ip) + 1
              neighbor_id_out(n_neighbor_out(ip),ip) = jp
            endif
          enddo
        enddo
      enddo
    endif
  enddo

!$OMP end do
!$OMP end parallel

  target_id(:)=0
if(TGV)then
  block
    integer :: center_i, center_j, offset
    integer :: i_low, i_mid, i_high
    integer :: j_low, j_mid, j_high
    
    ! 中央粒子の基準位置（5099から逆算）
    center_i = 50
    center_j = 51

    ! 中央からの距離（粒子数単位）
    ! offsetを大きくすると3×3の測定点配置が外側に広がる．
    offset = 35

    ! X方向（I軸）の3つのライン
    i_low  = center_i - offset
    i_mid  = center_i
    i_high = center_i + offset
    
    ! Y方向（J軸）の3つのライン
    j_low  = center_j - offset
    j_mid  = center_j
    j_high = center_j + offset
    
    ! 2次元位置 (I, J) から 1次元ID を自動計算して配置
    ! 1列101個の規則： ID = 101 * (J - 1) + I
    target_id(1) = 101 * (j_low  - 1) + i_low  ! 左下
    target_id(2) = 101 * (j_low  - 1) + i_mid -1  ! 下・中央
    target_id(3) = 101 * (j_low  - 1) + i_high  ! 右下
    
    target_id(4) = 101 * (j_mid  - 1) + i_low  ! 左・中央
    target_id(5) = 5099  ! 中央
    target_id(6) = 101 * (j_mid  - 1) + i_high  ! 右・中央
    
    target_id(7) = 101 * (j_high - 1) + i_low  ! 左上
    target_id(8) = 101 * (j_high - 1) + i_mid -1  ! 上・中央
    target_id(9) = 101 * (j_high - 1) + i_high  ! 右上
  end block
endif
if (CAVITY) then
  block
    integer :: center_i, center_j, offset
    integer :: i_low, i_mid, i_high
    integer :: j_low, j_mid, j_high
    
    ! 中央粒子の基準位置（1301から逆算）
    center_i = 26
    center_j = 26

    ! 中央からの距離（粒子数単位）
    ! 1列51粒子の場合のoffsetの目安：10～15．
    offset = 18  

    ! X方向（I軸）の3つのライン
    i_low  = center_i - offset
    i_mid  = center_i
    i_high = center_i + offset
    
    ! Y方向（J軸）の3つのライン
    j_low  = center_j - offset
    j_mid  = center_j
    j_high = center_j + offset
    
    ! 2次元位置 (I, J) から 1次元ID を自動計算して配置
    ! 1列51個の規則： ID = 51 * (J - 1) + I
    target_id(1) = 51 * (j_low  - 1) + i_low  ! 左下
    target_id(2) = 51 * (j_low  - 1) + i_mid  ! 下・中央
    target_id(3) = 51 * (j_low  - 1) + i_high  ! 右下
    
    target_id(4) = 51 * (j_mid  - 1) + i_low  ! 左・中央
    target_id(5) = 1301  ! 中央
    target_id(6) = 51 * (j_mid  - 1) + i_high  ! 右・中央
    
    target_id(7) = 51 * (j_high - 1) + i_low  ! 左上
    target_id(8) = 51 * (j_high - 1) + i_mid  ! 上・中央
    target_id(9) = 51 * (j_high - 1) + i_high  ! 右上
  end block
endif
if (KARMAN) then

    target_id(1) = 40367  ! 左上
    target_id(2) = 35160  ! 左中央
    target_id(3) = 29934
    target_id(4) = 35141  ! 左下

    target_id(5) = 28229-25+352*5
    target_id(6) = 28269-25+350*5
    target_id(7) = 35215-25
    target_id(8) = 42172-25-350*5
    target_id(9) = 42212-25-352*5
endif

flag_np(:) = 0

!$OMP parallel default(none)&
!$OMP shared(n_particle_input,n_neighbor_out,neighbor_id_out)&
!$OMP shared(flag_np,target_id)&
!$OMP private(i,j,k)
!$OMP do
do i = 1,n_particle_input
  if ( any(target_id == i) ) then
    flag_np(i) = 1
    do j = 1,n_neighbor_out(i)
      k = neighbor_id_out(j,i)
      flag_np(k) = 2
    enddo
  endif
enddo
!$OMP enddo
!$OMP end parallel

  return
end subroutine search_by_ll
end module mod_sph_search_by_ll
