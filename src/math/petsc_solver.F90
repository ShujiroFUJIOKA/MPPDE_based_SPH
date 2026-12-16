! Common PETSc linear solver infrastructure (real double, one MPI rank).
! PPE retains its projected MatShell operator; MPPDE and VM-SPH use AIJ.
module mod_petsc_solver
#include <petsc/finclude/petscksp.h>
  use petscksp
  use omp_lib, only: omp_get_wtime
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  type, public :: petsc_particle_solver
    private
    Mat :: a
    Vec :: x, b, residual
    KSP :: ksp
    logical :: initialized = .false.
    integer :: block_size = 0, last_build = 0, previous_iterations = 0
    integer :: rebuild_interval = 1, iter_threshold = 30, timing_interval = 100
    logical :: force_rebuild = .true., verify_residual = .true.
    logical :: direct = .false., scalar_mode = .false.
    logical, allocatable :: active_mask(:), border_mask(:)
    integer, allocatable :: counts(:), neighbors(:,:)
    PetscScalar, allocatable :: values(:)
    PetscBool :: error_on_failure = PETSC_TRUE
  end type

  public :: select_solver, configure_ksp, solve_ksp_once, read_solver_controls
  public :: read_boolean_option
  public :: pc_needs_rebuild, solve_particle_system, destroy_particle_solver

contains

  subroutine select_solver(prefix, backend)
    character(*), intent(in) :: prefix
    character(*), intent(out) :: backend
    PetscErrorCode :: ierr
    PetscBool :: found
    backend = 'petsc'
    call PetscOptionsGetString(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
         '-'//prefix//'solver', backend, found, ierr)
    call check(ierr, 'PetscOptionsGetString')
    if (.not.found) backend = 'petsc'
    if (trim(backend) /= 'petsc' .and. trim(backend) /= 'own') then
      write(*,*) 'Invalid -'//prefix//'solver: ', trim(backend)
      error stop 'solver must be petsc or own'
    endif
    write(*,'(A,A)') prefix//'solver = ', trim(backend)
  end subroutine

  subroutine read_boolean_option(option,default_value,value)
    character(*), intent(in) :: option
    logical, intent(in) :: default_value
    logical, intent(out) :: value
    PetscBool :: flag,found
    PetscErrorCode :: ierr
    flag=default_value
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER,option,flag,found,ierr)
    call check(ierr,option)
    value=default_value
    if (found) value=flag
  end subroutine read_boolean_option

  subroutine read_solver_controls(prefix, interval, threshold, timing, default_interval)
    character(*), intent(in) :: prefix
    integer, intent(out) :: interval, threshold, timing
    integer, intent(in) :: default_interval
    PetscInt :: value
    PetscBool :: found
    PetscErrorCode :: ierr
    value = default_interval
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
         '-'//prefix//'pc_rebuild_interval', value, found, ierr)
    call check(ierr, 'pc_rebuild_interval')
    interval = max(0,int(value))
    value = 30
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
         '-'//prefix//'pc_rebuild_iter_threshold', value, found, ierr)
    call check(ierr, 'pc_rebuild_iter_threshold')
    threshold = max(0,int(value))
    value = 100
    call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, &
         '-'//prefix//'timing_interval', value, found, ierr)
    call check(ierr, 'timing_interval')
    timing = max(0,int(value))
  end subroutine

  logical function pc_needs_rebuild(nst,last_build,previous_iterations,interval,threshold,force)
    integer, intent(in) :: nst,last_build,previous_iterations,interval,threshold
    logical, intent(in) :: force
    pc_needs_rebuild = force .or. last_build == 0
    if (interval > 0 .and. last_build > 0) then
      if (nst-last_build >= interval) pc_needs_rebuild = .true.
    endif
    if (threshold > 0 .and. previous_iterations > threshold) pc_needs_rebuild = .true.
  end function

  ! Configure a KSP already created and attached to the equation-specific A/P.
  ! Defer failure handling until after a possible fresh-PC retry.
  subroutine configure_ksp(ksp, prefix, default_ksp, default_pc, default_rtol, error_on_failure)
    KSP, intent(inout) :: ksp
    character(*), intent(in) :: prefix, default_ksp, default_pc
    PetscReal, intent(in) :: default_rtol
    PetscBool, intent(out) :: error_on_failure
    PC :: pc
    PetscErrorCode :: ierr
    PetscBool :: found
    character(80) :: actual_ksp
    PetscReal :: rtol,atol,dtol
    PetscInt  :: maxits
    call KSPSetOptionsPrefix(ksp,prefix,ierr)
    call check(ierr,'KSPSetOptionsPrefix')
    call KSPSetType(ksp,default_ksp,ierr)
    call check(ierr,'KSPSetType')
    call KSPSetPCSide(ksp,PC_RIGHT,ierr)
    call check(ierr,'KSPSetPCSide')
    call KSPGetPC(ksp,pc,ierr)
    call check(ierr,'KSPGetPC')
    call PCSetType(pc,default_pc,ierr)
    call check(ierr,'PCSetType')
    call KSPSetTolerances(ksp,default_rtol,PETSC_DEFAULT_REAL, &
         PETSC_DEFAULT_REAL,PETSC_DEFAULT_INTEGER,ierr)
    call check(ierr,'KSPSetTolerances')
    call KSPSetInitialGuessNonzero(ksp,PETSC_TRUE,ierr)
    call check(ierr,'KSPSetInitialGuessNonzero')
    call KSPSetFromOptions(ksp,ierr)
    call check(ierr,'KSPSetFromOptions')
    call KSPGetType(ksp,actual_ksp,ierr)
    call check(ierr,'KSPGetType')
    if (trim(actual_ksp) == 'preonly') then
      call KSPSetPCSide(ksp,PC_LEFT,ierr)
      call check(ierr,'KSPSetPCSide(preonly)')
      call KSPSetInitialGuessNonzero(ksp,PETSC_FALSE,ierr)
      call check(ierr,'KSPSetInitialGuessNonzero(preonly)')
    
      ! PREONLY skips the iterative solver tolerance options.
      ! Read them explicitly for the true residual verification.
      call KSPGetTolerances(ksp,rtol,atol,dtol,maxits,ierr)
      call check(ierr,'KSPGetTolerances(preonly)')
    
      call PetscOptionsGetReal(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER, &
           '-'//prefix//'ksp_rtol',rtol,found,ierr)
      call check(ierr,'ksp_rtol(preonly)')
    
      call PetscOptionsGetReal(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER, &
           '-'//prefix//'ksp_atol',atol,found,ierr)
      call check(ierr,'ksp_atol(preonly)')
    
      call KSPSetTolerances(ksp,rtol,atol,dtol,maxits,ierr)
      call check(ierr,'KSPSetTolerances(preonly)')
    endif
    error_on_failure = PETSC_TRUE
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER, &
         '-'//prefix//'ksp_error_if_not_converged',error_on_failure,found,ierr)
    call check(ierr,'ksp_error_if_not_converged')
    call KSPSetErrorIfNotConverged(ksp,PETSC_FALSE,ierr)
    call check(ierr,'KSPSetErrorIfNotConverged')
  end subroutine

  subroutine solve_ksp_once(ksp,b,x,reason,its)
    KSP, intent(inout) :: ksp
    Vec, intent(in) :: b
    Vec, intent(inout) :: x
    KSPConvergedReason, intent(out) :: reason
    PetscInt, intent(out) :: its
    PetscErrorCode :: ierr
    call KSPSolve(ksp,b,x,ierr)
    call check(ierr,'KSPSolve')
    call KSPGetConvergedReason(ksp,reason,ierr)
    call check(ierr,'KSPGetConvergedReason')
    call KSPGetIterationNumber(ksp,its,ierr)
    call check(ierr,'KSPGetIterationNumber')
  end subroutine

  ! All arrays use particle-major ordering. Scalar stencil mode repeats the
  ! scalar operator on each component; block mode keeps all couplings.
  ! Fixed MPPDE rows are identity, fixed neighbor columns are zero.
  subroutine solve_particle_system(s,prefix,nst,counts,neighbors,x,b,iter,num_iter, &
       diag_block,off_block,diag_scalar,off_scalar,active,skip_tol,skipped,rtol_used,atol_used,border_mask,border_eta)
    type(petsc_particle_solver), intent(inout) :: s
    character(*), intent(in) :: prefix
    integer, intent(in) :: nst,counts(:),neighbors(:,:)
    real(8), intent(inout) :: x(:,:)
    real(8), intent(in) :: b(:,:)
    integer, intent(out) :: iter,num_iter
    real(8), optional, intent(in) :: diag_block(:,:,:),off_block(:,:,:,:)
    real(8), optional, intent(in) :: diag_scalar(:),off_scalar(:,:)
    logical, optional, intent(in) :: active(:)
    real(8), optional, intent(in) :: skip_tol
    logical, optional, intent(out) :: skipped
    real(8), optional, intent(out) :: rtol_used,atol_used
    logical, optional, intent(in) :: border_mask(:)
    real(8), optional, intent(out) :: border_eta
    PetscErrorCode :: ierr
    PetscInt :: its,maxits
    KSPConvergedReason :: reason
    PetscReal :: rn,bn,rtol,atol,dtol,limit
    PetscScalar, pointer :: ptr(:)
    integer :: n,bs,i,j,k,r,c,q,attempt,nborder
    logical :: scalar_mode,changed,rebuild,accepted,skip,show_timing,bordered
    real(8) :: start_time,solve_time,t0

    start_time = omp_get_wtime()
    n = size(counts); bs = size(x,1)
    scalar_mode = present(diag_scalar)
    bordered=present(border_mask)
    if (bordered) then
      if (scalar_mode.or..not.present(border_eta)) error stop 'Invalid bordered system'
      if (size(border_mask)/=n.or.count(border_mask)==0) error stop 'Invalid border mask'
    endif
    if (present(border_eta)) border_eta=0.d0
    if (size(x,2) /= n .or. any(shape(b) /= shape(x))) error stop 'PETSc vector shape mismatch'
    if (size(neighbors,2) /= n) error stop 'PETSc neighbor shape mismatch'
    if (scalar_mode) then
      if (.not.present(off_scalar) .or. .not.present(active)) error stop 'Incomplete scalar stencil'
      if (size(diag_scalar) /= n .or. size(active) /= n) error stop 'Scalar stencil size mismatch'
    else
      if (.not.present(diag_block) .or. .not.present(off_block)) error stop 'Incomplete block stencil'
      if (any(shape(diag_block) /= [bs,bs,n])) error stop 'Block diagonal shape mismatch'
    endif
    if (n<=0.or.bs<=0) error stop 'Empty PETSc system'
    if (any(counts < 0) .or. any(counts > size(neighbors,1))) error stop 'Invalid neighbor count'
    if (scalar_mode) then
      if (size(off_scalar,2)/=n.or.size(off_scalar,1)<maxval(counts)) error stop 'Scalar stencil shape mismatch'
    else
      if (size(off_block,1)/=bs.or.size(off_block,2)/=bs.or. &
          size(off_block,3)<maxval(counts).or.size(off_block,4)/=n) error stop 'Block stencil shape mismatch'
    endif
    changed = .not.s%initialized
    if (s%initialized) then
      changed = (s%block_size /= bs .or. size(s%counts) /= n .or. &
                 size(s%neighbors,1) /= size(neighbors,1) .or. &
                 (s%scalar_mode .neqv. scalar_mode))
      if (.not.changed) changed = allocated(s%border_mask).neqv.bordered
      if (.not.changed.and.bordered) changed=any(s%border_mask.neqv.border_mask)
      if (.not.changed) changed = any(s%counts /= counts)
      if (.not.changed) then
        do i=1,n
          if (any(s%neighbors(1:counts(i),i) /= neighbors(1:counts(i),i))) then
            changed = .true.
            exit
          endif
        enddo
      endif
    endif
    if (changed) then
      call destroy_particle_solver(s)
      call initialize_particle_solver(s,prefix,counts,neighbors,bs,scalar_mode,border_mask)
    endif

    if (scalar_mode) then
      if (allocated(s%active_mask)) then
        if (any(s%active_mask .neqv. active)) s%force_rebuild=.true.
      endif
      s%active_mask=active
    endif

    ! Values in exactly the same order as the original COO indices.
    q = 0
    do i=1,n
      do j=0,counts(i)
        k=i
        if (j>0) k=neighbors(j,i)
        do r=1,bs
          if (scalar_mode) then
            q=q+1
            s%values(q)=0.d0
            if (j==0) then
              s%values(q)=1.d0
              if (active(i)) s%values(q)=diag_scalar(i)
            elseif (active(i).and.active(k)) then
              s%values(q)=off_scalar(j,i)
            endif
          else
            do c=1,bs
              q=q+1
              if (j==0) then
                s%values(q)=diag_block(r,c,i)
              else
                s%values(q)=off_block(r,c,j,i)
              endif
            enddo
          endif
        enddo
      enddo
    enddo
    if (bordered) then
      nborder=count(border_mask)
      do i=1,n
        if (.not.border_mask(i)) cycle
        q=q+1; s%values(q)=1.d0
        q=q+1; s%values(q)=1.d0/dble(nborder)
      enddo
      q=q+1; s%values(q)=0.d0
    endif
    if (q /= size(s%values)) error stop 'PETSc COO count mismatch'
    if (.not.all(ieee_is_finite(s%values))) error stop 'Nonfinite PETSc matrix'
    if (.not.all(ieee_is_finite(b)).or..not.all(ieee_is_finite(x))) error stop 'Nonfinite PETSc vector'
    call MatSetValuesCOO(s%a,s%values,INSERT_VALUES,ierr)
    call check(ierr,'MatSetValuesCOO')
    call VecGetArrayF90(s%b,ptr,ierr)
    call check(ierr,'VecGetArrayF90(b)')
    ptr(1:n*bs) = reshape(b,[n*bs])
    if (bordered) ptr(n*bs+1)=0.d0
    call VecRestoreArrayF90(s%b,ptr,ierr)
    call check(ierr,'VecRestoreArrayF90(b)')
    call VecNorm(s%b,NORM_2,bn,ierr)
    call check(ierr,'VecNorm(b)')
    ! Also report the configured tolerances when the caller skips the solve.
    if (present(rtol_used).or.present(atol_used)) then
      call KSPGetTolerances(s%ksp,rtol,atol,dtol,maxits,ierr)
      call check(ierr,'KSPGetTolerances')
      if (present(rtol_used)) rtol_used=rtol
      if (present(atol_used)) atol_used=atol
    endif
    if (present(skipped)) skipped=.false.
    if (scalar_mode.and.bn==0.d0) then
      x=0.d0
      iter=0; num_iter=0
      return
    endif
    call load_guess(s,x)
    skip=.false.
    if (present(skip_tol)) then
      if (skip_tol>0.d0 .and. bn>0.d0) then
        call true_residual(s,rn)
        skip=(rn/bn<skip_tol)
      endif
    endif
    if (skip) then
      if (present(skipped)) skipped=.true.
      iter=0; num_iter=0
      return
    endif

    rebuild=pc_needs_rebuild(nst,s%last_build,s%previous_iterations, &
         s%rebuild_interval,s%iter_threshold,s%force_rebuild.or.s%direct)
    accepted=.false.; num_iter=0; solve_time=0.d0
    do attempt=1,2
      call KSPSetReusePreconditioner(s%ksp,merge(PETSC_FALSE,PETSC_TRUE,rebuild),ierr)
      call check(ierr,'KSPSetReusePreconditioner')
      if (rebuild) then
        s%last_build=nst
        s%force_rebuild=.false.
      endif
      t0=omp_get_wtime()
      call solve_ksp_once(s%ksp,s%b,s%x,reason,its)
      solve_time=solve_time+omp_get_wtime()-t0
      num_iter=num_iter+int(its)
      call true_residual(s,rn)
      ! call KSPGetTolerances(s%ksp,rtol,atol,dtol,maxits,ierr)
      ! call check(ierr,'KSPGetTolerances')
      ! limit=max(atol,rtol*bn)
      call KSPGetTolerances(s%ksp,rtol,atol,dtol,maxits,ierr)
      call check(ierr,'KSPGetTolerances')

      write(*,*) 'PETSc rtol = ',rtol
      write(*,*) 'PETSc atol = ',atol
      write(*,*) 'PETSc norm(b) = ',bn

      if (present(rtol_used)) rtol_used=rtol
      if (present(atol_used)) atol_used=atol

      limit=max(atol,rtol*bn)
      accepted=(reason>0 .and. ieee_is_finite(rn))
      if (s%verify_residual) accepted=accepted.and.(rn<=limit)
      if (accepted.or.rebuild) exit
      rebuild=.true.
      call load_guess(s,x)
    enddo
    s%previous_iterations=int(its)
    s%force_rebuild=.not.accepted
    iter=0
    if (accepted) then
      call VecGetArrayReadF90(s%x,ptr,ierr)
      call check(ierr,'VecGetArrayReadF90(x)')
      x=reshape(ptr(1:n*bs),shape(x))
      if (bordered) border_eta=ptr(n*bs+1)
      call VecRestoreArrayReadF90(s%x,ptr,ierr)
      call check(ierr,'VecRestoreArrayReadF90(x)')
    else
      iter=min(-1,int(reason))
    endif
    show_timing=(nst<=3.or..not.accepted)
    if (s%timing_interval>0) show_timing=show_timing.or.mod(nst,s%timing_interval)==0
    if (show_timing) then
      write(*,'(A,I0,A,I0,A,I0,A,ES13.5,A,ES13.5,A,F10.5,A,F10.5)') &
        prefix//'nst=',nst,' its=',num_iter,' reason=',int(reason), &
        ' true residual=',rn,' target=',limit,' solve[s]=',solve_time, &
        ' total[s]=',omp_get_wtime()-start_time
    endif
    if (.not.accepted.and.s%error_on_failure) error stop 'PETSc linear solve rejected'
  end subroutine

  subroutine initialize_particle_solver(s,prefix,counts,neighbors,bs,scalar_mode,border_mask)
    type(petsc_particle_solver), intent(inout) :: s
    character(*), intent(in) :: prefix
    integer, intent(in) :: counts(:),neighbors(:,:),bs
    logical, intent(in) :: scalar_mode
    logical, optional, intent(in) :: border_mask(:)
    PetscErrorCode :: ierr
    PetscInt :: nsys,block
    PetscCount :: ncoo
    PetscInt, allocatable :: rows(:),cols(:)
    PetscBool :: found, verify
    character(80) :: actual_ksp
    PetscMPIInt :: ranks
    integer :: mpierr,n,i,j,k,r,c,q
    integer(8) :: nentries
    call MPI_Comm_size(PETSC_COMM_WORLD,ranks,mpierr)
    if (mpierr/=0.or.ranks/=1) error stop 'Particle PETSc backend requires one MPI rank'
    n=size(counts)
    nentries=(sum(int(counts,8))+int(n,8))*int(bs,8)
    if (.not.scalar_mode) nentries=nentries*int(bs,8)
    if (present(border_mask)) nentries=nentries+2_8*count(border_mask)+1_8
    if (nentries>huge(ncoo).or.nentries>huge(q)) error stop 'PETSc COO index overflow'
    if (int(n,8)*bs>huge(nsys).or.int(n,8)*bs>huge(q)) error stop 'PETSc vector index overflow'
    ncoo=int(nentries,kind(ncoo)); nsys=int(int(n,8)*bs,kind(nsys)); block=int(bs,kind(block))
    if (present(border_mask)) then
      if (nsys==huge(nsys).or.int(n,8)*bs>=huge(q)) error stop 'Bordered system index overflow'
      nsys=nsys+1; block=1
      s%border_mask=border_mask
    endif
    allocate(rows(ncoo),cols(ncoo),s%values(ncoo))
    s%counts=counts; s%neighbors=neighbors; s%block_size=bs
    s%scalar_mode=scalar_mode
    q=0
    do i=1,n
      do j=0,counts(i)
        k=i
        if (j>0) k=neighbors(j,i)
        if (k<1.or.k>n) error stop 'Invalid PETSc neighbor ID'
        do r=1,bs
          if (scalar_mode) then
            q=q+1
            rows(q)=int((i-1)*bs+r-1,kind(nsys))
            cols(q)=int((k-1)*bs+r-1,kind(nsys))
          else
            do c=1,bs
              q=q+1
              rows(q)=int((i-1)*bs+r-1,kind(nsys))
              cols(q)=int((k-1)*bs+c-1,kind(nsys))
            enddo
          endif
        enddo
      enddo
    enddo
    if (present(border_mask)) then
      do i=1,n
        if (.not.border_mask(i)) cycle
        q=q+1; rows(q)=i*bs-1; cols(q)=nsys-1
        q=q+1; rows(q)=nsys-1; cols(q)=i*bs-1
      enddo
      q=q+1; rows(q)=nsys-1; cols(q)=nsys-1
    endif
    call MatCreate(PETSC_COMM_WORLD,s%a,ierr)
    call check(ierr,'MatCreate')
    call MatSetSizes(s%a,nsys,nsys,nsys,nsys,ierr)
    call check(ierr,'MatSetSizes')
    call MatSetType(s%a,MATAIJ,ierr)
    call check(ierr,'MatSetType')
    call MatSetBlockSize(s%a,block,ierr)
    call check(ierr,'MatSetBlockSize')
    call MatSetOptionsPrefix(s%a,prefix,ierr)
    call check(ierr,'MatSetOptionsPrefix')
    call MatSetPreallocationCOO(s%a,ncoo,rows,cols,ierr)
    call check(ierr,'MatSetPreallocationCOO')
    deallocate(rows,cols)
    call MatCreateVecs(s%a,s%x,s%b,ierr)
    call check(ierr,'MatCreateVecs')
    call VecDuplicate(s%b,s%residual,ierr)
    call check(ierr,'VecDuplicate')
    call KSPCreate(PETSC_COMM_WORLD,s%ksp,ierr)
    call check(ierr,'KSPCreate')
    call KSPSetOperators(s%ksp,s%a,s%a,ierr)
    call check(ierr,'KSPSetOperators')
    if (scalar_mode) then
      call configure_ksp(s%ksp,prefix,KSPBCGS,PCJACOBI,1.d-6,s%error_on_failure)
    else
      call configure_ksp(s%ksp,prefix,KSPGMRES,PCILU,1.d-8,s%error_on_failure)
    endif
    call read_solver_controls(prefix,s%rebuild_interval,s%iter_threshold,s%timing_interval,1)
    verify=PETSC_TRUE
    call PetscOptionsGetBool(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER, &
      '-'//prefix//'verify_true_residual',verify,found,ierr)
    call check(ierr,'verify_true_residual')
    s%verify_residual=verify
    call KSPGetType(s%ksp,actual_ksp,ierr)
    call check(ierr,'KSPGetType')
    s%direct=(trim(actual_ksp)=='preonly')
    s%initialized=.true.; s%force_rebuild=.true.
  end subroutine

  subroutine load_guess(s,x)
    type(petsc_particle_solver), intent(inout) :: s
    real(8), intent(in) :: x(:,:)
    PetscScalar, pointer :: ptr(:)
    PetscErrorCode :: ierr
    call VecGetArrayF90(s%x,ptr,ierr)
    call check(ierr,'VecGetArrayF90(x)')
    ptr(1:size(x))=reshape(x,[size(x)])
    if (allocated(s%border_mask)) ptr(size(x)+1)=0.d0
    call VecRestoreArrayF90(s%x,ptr,ierr)
    call check(ierr,'VecRestoreArrayF90(x)')
  end subroutine

  subroutine true_residual(s,rn)
    type(petsc_particle_solver), intent(inout) :: s
    PetscReal, intent(out) :: rn
    PetscScalar :: minus_one
    PetscErrorCode :: ierr
    minus_one=-1.d0
    call MatMult(s%a,s%x,s%residual,ierr)
    call check(ierr,'MatMult')
    call VecAYPX(s%residual,minus_one,s%b,ierr)
    call check(ierr,'VecAYPX')
    call VecNorm(s%residual,NORM_2,rn,ierr)
    call check(ierr,'VecNorm(residual)')
  end subroutine

  subroutine destroy_particle_solver(s)
    type(petsc_particle_solver), intent(inout) :: s
    PetscErrorCode :: ierr
    if (.not.s%initialized) return
    call KSPDestroy(s%ksp,ierr)
    call check(ierr,'KSPDestroy')
    call VecDestroy(s%x,ierr)
    call check(ierr,'VecDestroy(x)')
    call VecDestroy(s%b,ierr)
    call check(ierr,'VecDestroy(b)')
    call VecDestroy(s%residual,ierr)
    call check(ierr,'VecDestroy(residual)')
    call MatDestroy(s%a,ierr)
    call check(ierr,'MatDestroy')
    deallocate(s%counts,s%neighbors,s%values)
    if (allocated(s%active_mask)) deallocate(s%active_mask)
    if (allocated(s%border_mask)) deallocate(s%border_mask)
    s%initialized=.false.; s%last_build=0; s%previous_iterations=0
    s%force_rebuild=.true.
  end subroutine

  subroutine check(ierr,where)
    PetscErrorCode, intent(in) :: ierr
    character(*), intent(in) :: where
    if (ierr/=0) then
      write(*,*) 'PETSc error: ',trim(where),ierr
      error stop 'PETSc API failure'
    endif
  end subroutine
end module mod_petsc_solver
