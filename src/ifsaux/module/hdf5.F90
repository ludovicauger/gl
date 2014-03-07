#ifdef USE_HDF5

!-- When using HDF5 i.e. under flag -DUSE_HDF5
!   To satisfy our make/build-environments only

MODULE HDF5
LOGICAL L_NOTHING_HDF5
END MODULE HDF5

#else

!-- When *not* using HDF5 ...

MODULE DUMMY_HDF5
LOGICAL L_NOTHING_HDF5
END MODULE DUMMY_HDF5

#endif
