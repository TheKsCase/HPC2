include ${PETSC_DIR}/lib/petsc/conf/variables
include ${PETSC_DIR}/lib/petsc/conf/rules
	
kriging_PETSc: kriging_PETSc.o
	-${CLINKER} -o kriging_PETSc kriging_PETSc.o ${PETSC_LIB}
	${RM} kriging_PETSc.o
