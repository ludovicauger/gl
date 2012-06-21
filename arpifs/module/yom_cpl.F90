MODULE YOM_CPL

! --  1998-05-29
!  Modified : 00-02-18 JPh Piedelievre (MPI2)

!  Contents : variables for field symbolic names and restart files
!  --------

! -- cl_writ  : symbolic name for field to write

! -- cl_read  : symbolic name for field to READ

! -- cl_f_writ: restart file name for  field to WRITE

! -- cl_f_read: restart file name for  field to read

!     -------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM

USE PAR_COU   , ONLY : jpmaxfld

IMPLICIT NONE
SAVE
CHARACTER(len=8), DIMENSION(jpmaxfld) :: cl_writ, cl_read
CHARACTER(len=8), DIMENSION(jpmaxfld) :: cl_f_writ, cl_f_read
!     -------------------------------------------------------------------
END MODULE YOM_CPL
