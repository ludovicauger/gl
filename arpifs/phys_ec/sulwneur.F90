SUBROUTINE SULWNEUR(KLEV)

!**** *SULWNEUR*   - READ DATA FOR NEUROFLUX LONGWAVE RADIATION

!     PURPOSE.
!     --------
!           READ DATA FROM BINARY FILES. THE DATA ARE USED
!           FOR THE LONGWAVE RADIATION WHEN USING NEUROFLUX
!           APPROACH

!**   INTERFACE.
!     ----------
!        CALL *SULWNEUR* FROM SUECRAD

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOENEUR

!     METHOD.
!     -------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        Frederic Chevallier  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 09-1999

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOENEUR  , ONLY : NBNEUR,WNELN,RAPIN,ENTREEMOY,&
               &RAPOUT,SORTIEMOY,NCOU,NBR,NBNEURMAX,&
               &PDFSDX
USE YOPHNC   , ONLY : LERADFL2


IMPLICIT NONE

INTEGER_M :: KLEV
INTEGER_M :: IUNIT
CHARACTER(LEN=2)   :: CC
CHARACTER(LEN=100) :: CFILE

!      ----------------------------------------------------------------


IUNIT = 61
WRITE(CC,'(I2.2)') KLEV

IF (LERADFL2) THEN
!  CFILE='/vpp5000/ltmp/rd/pan/dataneur'//CC//'.bin'
  CFILE='dataneur'//CC//'.bin'
  OPEN(IUNIT,FILE=TRIM(CFILE),FORM="UNFORMATTED")

  READ(IUNIT) NCOU, NBNEURMAX, NBR
  ALLOCATE (NBNEUR(0:NCOU,NBR))
  ALLOCATE (WNELN(0:NBNEURMAX,NBNEURMAX,NCOU,NBR))
  ALLOCATE (RAPIN(NBNEURMAX,NBR))
  ALLOCATE (ENTREEMOY(NBNEURMAX,NBR))
  ALLOCATE (RAPOUT(NBNEURMAX,NBR))
  ALLOCATE (SORTIEMOY(NBNEURMAX,NBR))

  READ(IUNIT) NBNEUR
  READ(IUNIT) WNELN
  READ(IUNIT) RAPIN
  READ(IUNIT) ENTREEMOY
  READ(IUNIT) RAPOUT
  READ(IUNIT) SORTIEMOY

  CLOSE(IUNIT)
ENDIF

ALLOCATE (PDFSDX(2*KLEV+2,2,KLEV+1,KLEV+1))

!CFILE='/vpp5000/ltmp/rd/pan/datadfsdx'//CC//'.bin'
CFILE='datadfsdx'//CC//'.bin'
OPEN(IUNIT,FILE=TRIM(CFILE),FORM="UNFORMATTED")

READ(IUNIT) PDFSDX

CLOSE(IUNIT)

!   ------------------------------------------------------------------

RETURN
END SUBROUTINE SULWNEUR
