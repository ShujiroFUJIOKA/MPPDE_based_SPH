! Main program: time integration and solver lifecycle.
program main
#include <petsc/finclude/petscksp.h>
  use petscksp
  use glb_scr, only: nstep,method,frame_type,METHOD_ISPH,METHOD_VMSPH,FRAME_ALE
  use mod_simulation
  implicit none
  PetscErrorCode :: ierr
  PetscMPIInt :: ranks
  integer :: nst,mpierr

  PetscCallA(PetscInitialize(ierr))
  call MPI_Comm_size(PETSC_COMM_WORLD,ranks,mpierr)
  if (mpierr /= 0 .or. ranks /= 1) error stop 'This particle program requires one MPI rank'
  call initialize_simulation()

  do nst = 1,nstep
    call begin_step(nst)
    call advance_geometry(nst)
    call advance_velocity_terms()
    if (frame_type == FRAME_ALE) call advance_ale(nst)

    select case (method)
    case (METHOD_ISPH)
      call advance_isph(nst)
    case (METHOD_VMSPH)
      call advance_vmsph(nst)
    case default
      error stop 'Unknown flow method'
    end select

    call advance_position()
    call output_step(nst)
    call write_timing(nst)
  enddo

  call finalize_simulation()
  PetscCallA(PetscFinalize(ierr))
end program main
