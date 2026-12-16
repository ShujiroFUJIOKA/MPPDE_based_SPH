! 計算条件と粒子データの読み込み
module mod_sph_input
  implicit none
contains

subroutine input0
  use glb_fio
  use glb_scr, kwrite => output_interval, grav => gravity
  implicit none
  integer :: ios
  character(len=256) :: err_msg

  namelist/input     /irflug, ndim, EP, dx, dt, end_time, kwrite
  namelist/framework /method, frame_type, PCT, mppde_switch
  namelist/simulation/CAVITY, KARMAN, TGV, B_STEP
  namelist/mppde_param/alpha_h,monitor_max
  namelist/mmpde_param/alpha_h,monitor_max  ! 旧入力形式との互換性

  ndim = 2
  frame_type = -1
  PCT   = .false.
  method = -1
  mppde_switch = .false.
  CAVITY       = .false.
  KARMAN       = .false.
  TGV          = .false.
  B_STEP       = .false.
  
  rewind(rf1); read(rf1, nml=input     , iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /input/'; stop;  endif

  rewind(rf1); read(rf1, nml=framework , iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /framework/'; stop;  endif

  if (method /= FRAME_EULER .and. method /= FRAME_ALE) &
    error stop "Invalid or missing method (0=ISPH, 1=VM-SPH)"

  if (frame_type /= FRAME_EULER .and. frame_type /= FRAME_ALE) &
    error stop "Invalid or missing frame_type (0=Euler, 1=ALE)"

  rewind(rf1); read(rf1, nml=simulation, iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /simulation/'; stop;  endif

  if(frame_type == FRAME_ALE)then
    rewind(rf1); read(rf1, nml=mppde_param, iostat=ios)
    if (ios < 0) then
      rewind(rf1); read(rf1, nml=mmpde_param, iostat=ios)
    endif
    if (ios /= 0)then ; write(*,*) 'Error reading namelist /mppde_param/ (or legacy /mmpde_param/)'; stop;  endif  
  endif

  if(ndim.eq.2)then
    n_basis=5
  else
    n_basis=9
  endif
  ndof = ndim+1
  
  h_length     = 1.2d0*dx
  h_kernel     = h_length
  r_s          = h_length
  nstep   = int((end_time+1.d-10)  / dt)

write(*,*) "irflug=", irflug
write(*,*) "EP=", EP
write(*,*) "dx=", dx
write(*,*) "dt=", dt
write(*,*) "end_time=", end_time
write(*,*) "kwrite=", kwrite

  write(*,*)"### Debug input: parameters"
  if(irflug .eq. 1)write(*,*)"   centi meter scale"
  if(irflug .eq. 2)write(*,*)"   meter scale"
  write(*,*)"total step                = ", nstep
  write(*,*)"time increment            = ", dt
  write(*,*)"time / output             = ", dble(kwrite)*dt
  write(*,*)"particles dist_comp            = ", dx
  
  return
end subroutine input0

! -------------------------  入力データの読み込み  -------------------------------------------
subroutine input
  use mpn_code
  use glb_ary
  use glb_scr, kwrite => output_interval, grav => gravity
  use glb_fio

  implicit none

  integer  :: i, ierr, num_o, id
  integer  :: nproc_in_file

  integer  :: n_circle
  real(8)  :: dist_comp, normal_norm, dxyz_comp(ndim), nu_tmp, y_tmp
  real(8)  :: D_xcenter_ct
  real(8)  :: D_xcenter_tmp
  real(8)  :: D_center_tmp(ndim)
  real(8)  :: D_diameter_tmp

  integer  :: ios

  namelist/physics/rho_w,grav,nu_tmp
  namelist/cavity_set/v_cavity,grav,nu_tmp
  namelist/karmman_set/v_karman,D_diameter,grav,nu_tmp,D_xcenter_ct,pattern_karman
  namelist/TGV_set/v_TGV,grav,nu_tmp
  namelist/bstep_set/v_bstep,h_step,grav,nu_tmp

  rewind(rf1); read(rf1, nml=physics, iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /physics/'; stop;  endif

  if(KARMAN)then
    rewind(rf1); read(rf1, nml=karmman_set, iostat=ios)
    if (ios /= 0)then ; write(*,*) 'Error reading namelist /karmman_set/'; stop;  endif
    if(pattern_karman.eq.1)then
      xminmax_karman(1) = -20.d0*D_diameter
      xminmax_karman(2) =  50.d0*D_diameter
      yminmax_karman(1) = -20.d0*D_diameter
      yminmax_karman(2) =  20.d0*D_diameter
    else
      xminmax_karman(1) = -40.d0*D_diameter
      xminmax_karman(2) =  50.d0*D_diameter
      yminmax_karman(1) = -40.d0*D_diameter
      yminmax_karman(2) =  40.d0*D_diameter
    endif

    D_center(1)       = 0.d0
    D_center(2)       = 0.d0
  endif

  if(B_STEP)then
    rewind(rf1); read(rf1, nml=bstep_set, iostat=ios)
    if (ios /= 0)then ; write(*,*) 'Error reading namelist /bstep_set/'; stop;  endif
    xminmax_bstep(1) = 0.d0
    if(PCT)then
      xminmax_bstep(2) = (40.d0)*h_step
    else
      xminmax_bstep(2) = (60.d0)*h_step
    endif
    yminmax_bstep(1) = 0.d0
    yminmax_bstep(2) = 2.d0*h_step

    xystep_bstep  (1) = 0.d0
    xystep_bstep  (2) = h_step
  endif

  if(CAVITY)then
    rewind(rf1); read(rf1, nml=cavity_set, iostat=ios)
    if (ios /= 0)then ; write(*,*) 'Error reading namelist /cavity_set/'; stop;  endif
  endif

  if(TGV)then
    rewind(rf1); read(rf1, nml=TGV_set, iostat=ios)
    if (ios /= 0)then ; write(*,*) 'Error reading namelist /TGV_set/'; stop;  endif
  endif

  if ( irflug.eq.1 ) then

    num_o = 0 
    do i=1,n_particle
      read(rf2,*) particle_id_orig(i),mpn(i),xyz_comp(1,i),xyz_comp(2,i),xyz_comp(3,i),vel(1,i),vel(2,i),vel(3,i), &
                  pdist(i),pnorm(1,i),pnorm(2,i),pnorm(3,i)

      id         = i - num_o  

      particle_id_orig   (  id)=particle_id_orig (  i)-num_o
      mpn    (  id)=mpn  (  i)
      xyz_comp    (:,id)=xyz_comp  (:,i)
      vel    (:,id)=vel  (:,i)
      vel_w  (:,id)=vel  (:,i)
      vel_c  (:,id)=0.d0
      pdist  (  id)=pdist(  i)
      pnorm  (:,id)=pnorm(:,i)

      xyz_phys(1:ndim,id) = xyz_comp    (1:ndim,id)

      acc_body(1,id) = 0.d0  
      acc_body(2,id) = -1.d0  
      fnu(id)    = nu_tmp
      acc_body(3,id) = 0.d0
      rho(id)    = rho_w
      if( mpn(id).eq.MPN_FLUID ) then  ! 流体粒子
        ppe_row_type(id)  = 1
        bc_p(id)= 0
        bc_v(id)= 0
      elseif(mpn(id).eq.MPN_BOX) then  ! 壁面粒子
        ppe_row_type(id)  = 0
        bc_p(id)= BOX_NEUMANN
        bc_v(id)= BOX_NO_SLIP
      endif

      if(CAVITY.or.KARMAN.or.TGV)then
        if(mpn(id).eq.MPN_BOX)then
          if (maxval(dabs(pnorm(1:ndim,id))) .lt. 1.d0-1.d-1) then
            num_o = num_o + 1
          endif
        endif
      endif

      if(B_STEP)then
        if(mpn(id).eq.MPN_BOX)then
          if(dabs(pnorm(1,id)).lt.1.d0.and.dabs(pnorm(2,id)).lt.1.d0)then
          num_o=num_o+1
          endif
        endif
      endif

      if(KARMAN)then
        D_center_tmp(:) = D_center(:)
        D_diameter_tmp  = D_diameter
        if(PCT) D_center_tmp(1) = D_xcenter_ct
        if(PCT) D_diameter_tmp  = 2.d0*D_diameter
        if(mpn(id).ne.MPN_BOX)then
          dxyz_comp(1) = xyz_comp(1,id)-D_center_tmp(1)
          dxyz_comp(2) = xyz_comp(2,id)-D_center_tmp(2)
          dist_comp = norm2(dxyz_comp)
          if(dist_comp.lt.0.5d0*D_diameter_tmp + 0.5d0*dx) num_o=num_o+1
        endif
      endif

! === 入力粒子の整形（trim_input.F90）========================
#ifdef TRIM
      call trim_input(id,num_o)
#endif
! ================================================================

    end do

    n_particle = n_particle-num_o
    n_particle_input  = n_particle

    do i = 1, n_particle
      p(i)  = 0.d0
      acc_body(1,i) = acc_body(1,i)* grav
      acc_body(2,i) = acc_body(2,i)* grav
      acc_body(3,i) = acc_body(3,i)* grav
      fmass(i) = rho(i)*(dx**ndim)
      if(KARMAN)then
        if(xyz_comp(1,i).le.xminmax_karman(1)+1.d-3*dx)then
          bc_p(i) = BOX_NEUMANN
          bc_v(i) = BOX_INFLOW
          vel(1,i) = v_karman
        elseif(xyz_comp(1,i).ge.xminmax_karman(2)-1.d-3*dx)then
          bc_p(i) = BOX_DIRICHLET
          bc_v(i) = BOX_OUTFLOW
          p(i) = 0.d0
        endif

        if(xyz_comp(2,i).le.yminmax_karman(1)+1.d-3*dx.or.xyz_comp(2,i).ge.yminmax_karman(2)-1.d-3*dx)then
          bc_p(i) = BOX_NEUMANN
          bc_v(i) = BOX_FREE_SLIP
        endif

      endif

      if(TGV)then
        if(mpn(i).eq.MPN_BOX)then
          bc_p(i) = BOX_NEUMANN
          bc_v(i) = BOX_FREE_SLIP
        else
          vel(1,i) =  v_TGV*dsin(xyz_comp(1,i)*pi/100.d0)*dcos(xyz_comp(2,i)*pi/100.d0)
          vel(2,i) = -v_TGV*dcos(xyz_comp(1,i)*pi/100.d0)*dsin(xyz_comp(2,i)*pi/100.d0)
          p(i)     = 0.25d0 * v_TGV**2 * (dcos(2.d0*xyz_comp(1,i)*pi/100.d0) + dcos(2.d0*xyz_comp(2,i)*pi/100.d0))
        endif
      endif

      if(B_STEP)then
        if(mpn(i).eq.MPN_BOX)then
          if(xyz_comp(1,i).le.xminmax_bstep(1))then
            if(xyz_comp(2,i).lt.xystep_bstep(2))then
              bc_p(i) = BOX_NEUMANN
              bc_v(i) = BOX_NO_SLIP
            else
              bc_p(i) = BOX_NEUMANN
              bc_v(i) = BOX_INFLOW
              y_tmp = xyz_comp(2,i)-xystep_bstep(2)
              vel(1,i) = 6.d0*v_bstep*y_tmp/h_step*(1.d0-y_tmp/h_step)
            endif
          elseif(xyz_comp(1,i).ge.xminmax_bstep(2))then
            bc_p(i) = BOX_DIRICHLET
            bc_v(i) = BOX_OUTFLOW
            p(i) = 0.d0
          else
            bc_p(i) = BOX_NEUMANN
            bc_v(i) = BOX_NO_SLIP
          endif
        endif
      endif
    end do

  endif
! --------------------------------------------------------------------------

if(KARMAN)then
  n_circle = nint(2.d0*pi*0.5d0*D_diameter_tmp/dx)
  do i = n_particle+1,n_particle + n_circle
    xyz_comp(1,i) = D_center_tmp(1) + 0.5d0*D_diameter_tmp * dcos(2.0d0 * pi * dble(i-1-n_particle) / dble(n_circle))
    xyz_comp(2,i) = D_center_tmp(2) + 0.5d0*D_diameter_tmp * dsin(2.0d0 * pi * dble(i-1-n_particle) / dble(n_circle))
    xyz_comp(3,i) = 0.d0
    xyz_phys(:,i) = xyz_comp(:,i)
    particle_id_orig(i)=i
    mpn (i)=MPN_BOX
    pnorm(1,i)=(D_center_tmp(1) - xyz_comp(1,i))/(0.5d0*D_diameter_tmp)
    pnorm(2,i)=(D_center_tmp(2) - xyz_comp(2,i))/(0.5d0*D_diameter_tmp)
    pnorm(3,i)=0.d0
    normal_norm = norm2(pnorm(1:ndim,i))
    pnorm(:,i)=pnorm(:,i)/normal_norm
    acc_body(:,i)=0.d0
    fnu(i)    = nu_tmp
    rho(i)    = rho_w
    fmass(i) = rho(i)*dx**ndim
    ppe_row_type(i)  = 0
    bc_p(i)= BOX_NEUMANN
    bc_v(i)= BOX_NO_SLIP
  enddo
  n_particle = n_particle + n_circle
  n_particle_input  = n_particle
endif

! ------------ 長さ単位の換算 ----------------------------------------------------

  if ( irflug.eq.2 ) then

    rho_w = 1000.d0

    do i=1,n_particle

      read(rf2,*)particle_id_orig(i),mpn(i),xyz_comp(1,i),xyz_comp(2,i),xyz_comp(3,i),vel(1,i),vel(2,i),vel(3,i), &
          pdist(i),pnorm(1,i),pnorm(2,i),pnorm(3,i)

      if( mpn(i).eq.MPN_FLUID ) then  ! 流体粒子
        acc_body(1,i) = 0.d0  
        acc_body(2,i) = -1.d0  
        acc_body(3,i) = 0.d0
        ppe_row_type(i)  = 1
        rho(i)    = rho_w
        fnu(i)    = 9.8E-7
      elseif(mpn(i).le.MPN_BOX) then  ! 壁面粒子
        acc_body(1,i) = 0.d0  
        acc_body(2,i) = 0.d0  
        acc_body(3,i) = 0.d0
        ppe_row_type(i)  = 0
        rho(i)    = rho_w  ! 流体と同じ値を使用
        fnu(i)    = 0.d0
      endif

    end do

    grav = 9.8d0

    do i = 1, n_particle
      p(i)  = 0.d0
      acc_body(1,i) = acc_body(1,i)* grav
      acc_body(2,i) = acc_body(2,i)* grav
      acc_body(3,i) = acc_body(3,i)* grav
      fmass(i) = rho(i)*(dx**ndim)
    end do

  endif
! --------------------------------------------------------------------------

return
end subroutine input 

end module mod_sph_input
