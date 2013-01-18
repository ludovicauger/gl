#ifdef __INTEL_COMPILER

!-- The Intel ifort-compiler has its own proper if*-modules for diagnostix
MODULE DUMMY_IFPORT
LOGICAL L_NOTHING_IFPORT
END MODULE DUMMY_IFPORT

#else

!   We need this for non-ifort compilers to satisfy our
!   make/build-environments only
MODULE IFPORT
LOGICAL L_NOTHING_IFPORT
END MODULE IFPORT

#endif

