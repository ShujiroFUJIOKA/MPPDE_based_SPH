include ${PETSC_DIR}/lib/petsc/conf/variables

FC = ifort
CC = gcc

#107
# FFLAGS = -O3 -parallel -qopenmp -mkl -shared-intel -heap-arrays -traceback -fpp

#genkai
FFLAGS = -O3 -xCORE-AVX512 -qopenmp -qmkl -shared-intel -heap-arrays -traceback -g -diag-disable=10448
LDFLAGS =

CPP = -fpp $(DDIMENSION) $(DCASE) $(DWALL_BC) $(DFRAME)

INCLUDE = -I ./include $(PETSC_FC_INCLUDES)
MOD_DIR = -module ./include

BIN_DIR      = ./bin
SRC_DIR      = ./src
SYS_DIR      = ./src/sys
MATH_DIR     = ./src/math
IO_DIR       = ./src/io
GEOM_DIR     = ./src/geom
SPH_DIR      = ./src/sph
ANALYSIS_DIR = ./src/analysis
OBJ_DIR      = ./obj

# Search sources in src and its layer directories
VPATH = $(SRC_DIR):$(SYS_DIR):$(MATH_DIR):$(IO_DIR):$(GEOM_DIR):$(SPH_DIR):$(ANALYSIS_DIR)

# include ${PETSC_DIR}/lib/petsc/conf/rules

MAKE = make
CD   = cd
CP   = cp
RM   = rm -rf
AR   = - ar ruv

BIN = isph

TARGETS = \
$(addprefix $(BIN_DIR)/, $(BIN))

# ---------------------------
# Source files
# ---------------------------

SRC_LIST =                     \
modules.F90                    \
allocate.F90                   \
math.F90                       \
inverse.F90                    \
lssph.F90                      \
geo_mg.F90                     \
petsc_solver.F90               \
solve_poisson_own.F90          \
solve_poisson.F90              \
sub_output_vtk.F90             \
mk_link_list.F90               \
search_by_ll.F90               \
calc_jacobi.F90                \
calc_velocity_terms.F90        \
calc_monitor.F90               \
calc_ale_vel.F90               \
lim_ale_vel.F90                \
calc_advection_terms.F90       \
set_tau_vms.F90                \
predictor.F90                  \
assemble_ppe.F90               \
assemble_vmsph.F90             \
solve_vmsph.F90                \
solve_ppe.F90                  \
calc_pressure_gradient.F90     \
corrector.F90                  \
update_particle_position.F90  \
iccg.F90                       \
bcgstb.F90                     \
bcgstb_w.F90                   \
ct_define_cavity.F90           \
ct_define_karman.F90           \
ct_define_bstep.F90            \
trim_input.F90                 \
measure_TGV.F90                \
measure_cavity.F90             \
measure_bstep.F90              \
measure_karman.F90             \
input.F90                      \
flopen.F90                     \
simulation.F90                 \
main.F90

OBJS = $(addprefix $(OBJ_DIR)/, $(SRC_LIST:.F90=.o))

all: $(TARGETS)

$(BIN_DIR)/$(BIN): $(OBJS)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $@ $^ $(LIBS) $(PETSC_KSP_LIB)

$(OBJ_DIR)/%.o: %.F90
	$(FC) $(CPP) $(FFLAGS) $(INCLUDE) $(MOD_DIR) -c $< -o $@

clean:
	$(RM) \
	$(OBJ_DIR)/*.o \
	$(TARGETS) \
	./include/*.mod

.PHONY: all clean
.PRECIOUS: $(OBJ_DIR)/%.o
.NOTPARALLEL: