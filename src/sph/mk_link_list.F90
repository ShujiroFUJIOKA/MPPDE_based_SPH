! 計算空間のセル連結リストの構築
module mod_sph_mk_lint_list
  implicit none
  
  private
  public :: mk_link_list
contains

subroutine mk_link_list

  use mpn_code
  use glb_scr
  use glb_ary
  use glb_link

  implicit none

  integer :: i
  integer, allocatable :: k_cel(:)
  integer :: icel
  integer :: ic1,ic2,ic3
  real(8), save :: cell_width

  cell_width = 2.5d0*h_length
  nc1 = ceiling((xyz_max(1)-xyz_min(1))/cell_width)
  nc2 = ceiling((xyz_max(2)-xyz_min(2))/cell_width)
  if(ndim.eq.3)then
    nc3 = ceiling((xyz_max(3)-xyz_min(3))/cell_width)
    ncel = nc1*nc2*nc3
  else
    ncel = nc1*nc2
  endif

  if(allocated(np_ic))             deallocate  ( np_ic )
  if(allocated(ipst_ic_l))         deallocate  ( ipst_ic_l )
  if(allocated(k_cel))             deallocate  ( k_cel )
  if(allocated(flag_box_cell))     deallocate  ( flag_box_cell )

  allocate  ( np_ic(ncel) )
  allocate  ( ipst_ic_l(ncel) )
  allocate  ( k_cel(ncel) )
  allocate  ( flag_box_cell(ncel) )

  np_ic(:) = 0
  ipst_ic_l(:) = 0
  cell_no_ip(:) = 0
  ip_no_cell(:) = 0
  k_cel(:) = 0
  flag_box_cell(:) = 0
  ipst_ic_l(1) = 1

!$OMP parallel default(none) &
!$OMP shared(n_particle,np_ic,cell_no_ip) &
!$OMP shared(xyz_comp,xyz_max,xyz_min) &
!$OMP shared(nc1,nc2,nc3,ncel) &
!$OMP shared(cell_width,flag_box_cell,mpn,ndim) &
!$OMP private(i,ic1,ic2,ic3,icel)
!$OMP do reduction(+: np_ic)

  do i=1, n_particle
    ic1 = ceiling((xyz_comp(1,i)-xyz_min(1))/cell_width)
    ic2 = ceiling((xyz_comp(2,i)-xyz_min(2))/cell_width)
    if(ndim.eq.3)then
      ic3 = ceiling((xyz_comp(3,i)-xyz_min(3))/cell_width)
    endif

    if(ic1.gt.nc1) write(*,*)'ic1 is larger than nc1 : ic1 =', ic1
    if(ic1.le.0  ) write(*,*)'ic1 is smaller than 0  : ic1 =', ic1
    if(ic2.gt.nc2) write(*,*)'ic2 is larger than nc2 : ic2 =', ic2
    if(ic2.le.0  ) write(*,*)'ic2 is smaller than 0  : ic2 =', ic2
    if(ndim.eq.3)then
      if(ic3.gt.nc3) write(*,*)'ic3 is larger than nc3 : ic3 =', ic3
      if(ic3.le.0  ) write(*,*)'ic3 is smaller than 0  : ic3 =', ic3
      icel = (nc1*nc2)*(ic3-1) + (nc1)*(ic2-1) + ic1
    else
      icel = (nc1)*(ic2-1) + ic1
    endif

    if(icel .gt. ncel)then
      write(*,*)'### Debug mk_link_list: icel is larger than ncel or particle is outside of the domain'
      stop
    endif

    cell_no_ip(i) = icel
    np_ic(icel) = np_ic(icel) + 1
    if(mpn(i).eq.MPN_BOX)then
      flag_box_cell(icel) = 1
    endif
  enddo

!$OMP end do
!$OMP end parallel

  do i = 2, ncel
    ipst_ic_l(i) = ipst_ic_l(i-1) + np_ic(i-1)
  enddo
  if(ipst_ic_l(ncel)+np_ic(ncel)-1 .ne. n_particle)then
    write(*,*)'### Debug mk_link_list: ipst_ic_l or np_ic are in trouble'
    write(*,*)'                        ipst_ic_l + np_ic-1, nnp = ',ipst_ic_l(ncel)+np_ic(ncel)-1, ', ', n_particle

    stop
  endif

  do i=1, n_particle
    icel = cell_no_ip(i)
    ip_no_cell(k_cel(icel) + ipst_ic_l(icel)) = i
    k_cel(icel) = k_cel(icel) + 1
  enddo

return
end subroutine mk_link_list

end module mod_sph_mk_lint_list
