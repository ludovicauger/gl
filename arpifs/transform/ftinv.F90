SUBROUTINE FTINV(KGL1,KGL2,PGA,PWORK,KWORK,KFIELDS,KFFIELDS)

!**** *FTINV* - Inverse Fourier transform

!     Purpose.
!     --------
!        Tranform from Fourier space to grid point space state variables
!        for t and traj. depending on mode of integration.
!        Set coefficents outside truncation limit to zero.

!**   Interface.
!     ----------
!        *CALL* *FTINV(...)*

!        Explicit arguments :
!        --------------------  KGL1 - first row of latitude
!                              KGL2 - last row of latitude
!                              PGA   - grid point array
!                              PWORK(KWORK) - working array for the FFT
!                              KFIELDS - number of fields in PGA
!                              KFFIELDS -  dimension for max number of fields 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         ZERO - set part of array to zero
!         FFT99 - from ECLIB (see ECLIB documentation)
!         EXTMERB - copy meridians across the 0 meridian

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-16
!        =91-08-02= Mats Hamrud and Philippe Courtier uv formulation
!                                                     Physic's data flow
!                                                     t-dt initialization
!                                                     grid extensions
!        =95-10-01= MPP Group *ECMWF* Message Passing option added
!        =99-03-29= Deborah Salmond  JUMP changed to 1
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,NPROMAG
USE YOMCT0   , ONLY : LMESSP
USE YOMFFT   , ONLY : TRIGS    ,NFAX
USE YOMGEM   , ONLY : NLOEN    ,NMEN
USE YOMSC2   , ONLY : NSTABUF  ,NCIST


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELDS
INTEGER_M :: KFFIELDS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KWORK




REAL_B :: PWORK(KWORK),PGA(KFFIELDS,NPROMAG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJUMP, ILEN, IST, JLAT
INTEGER_M :: II,    JJ


!     ------------------------------------------------------------------

!*       1.    RESET TO 0 OUTSIDE TRUNCATION, FOURIER TRANSFORM.
!              -------------------------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JLAT,IST,ILEN,IJUMP,JJ,PWORK)
DO JLAT=KGL1,KGL2
  IST=2*(NMEN(JLAT)+1)+1
  ILEN=NLOEN(JLAT)+3-IST
  IJUMP=1

  DO JJ=1,ILEN
    DO II=1,KFIELDS
      PGA(II,IST+NSTABUF(JLAT)+JJ-1)=0.0
    ENDDO
  ENDDO

  CALL FFT99(PGA(1,NCIST(JLAT)),PWORK,TRIGS(1,JLAT),&
   &NFAX(1,JLAT),KFFIELDS,IJUMP,NLOEN(JLAT),KFIELDS,1)

ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

!*       2.    MERIDIONAL EXTENSION
!              --------------------

IF (.NOT.LMESSP) THEN

DO JLAT=KGL1,KGL2

  DO II=1,KFIELDS
    PGA(II,NSTABUF(JLAT))=PGA(II,NSTABUF(JLAT)+NLOEN(JLAT))
    PGA(II,NSTABUF(JLAT)+NLOEN(JLAT)+1)=PGA(II,NSTABUF(JLAT)+1)
    PGA(II,NSTABUF(JLAT)+NLOEN(JLAT)+2)=PGA(II,NSTABUF(JLAT)+2)
  ENDDO

ENDDO

ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FTINV
