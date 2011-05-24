#ifdef __INTEL_COMPILER

!-- The Intel ifort-compiler has its own proper if*-modules for diagnostix
MODULE DUMMY_IFCORE
LOGICAL L_NOTHING_IFCORE
END MODULE DUMMY_IFCORE

#else

!   We need this for non-ifort compilers to satisfy our
!   make/build-environments only
MODULE IFCORE
LOGICAL L_NOTHING_IFCORE
END MODULE IFCORE

#endif
