SUBROUTINE FTDIRAD(KGL1,KGL2,PGA,PWORK,KWORK,KFIELDS,KFFIELDS)

!**** *FTDIRAD* - Direct Fourier transform - adjoint

!     Purpose.
!     --------
!        Tranform from grid point space to Fourier space.

!**   Interface.
!     ----------
!        *CALL* *FTDIRAD(...)*

!        Explicit arguments :
!        --------------------  KGL1 - first row of latitude
!                              KGL2 - last row of latitude
!                              PWORK(KWORK) - working array for the FFT
!                              PGA - gridpoint array
!                              KFIELDS - number of fields in PGA
!                              KFFIELDS -  dimension for max number of fields 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------


!     Externals.
!     ----------
!         ZERO - set part of array to zero
!         FFT99AD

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
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMAG
USE YOMFFT   , ONLY : TRIGS    ,NFAX
USE YOMGEM   , ONLY : NLOEN    ,NMEN
USE YOMSC2   , ONLY : NSTABUF  ,NCIST


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFFIELDS
INTEGER_M :: KFIELDS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KWORK




REAL_B :: PWORK(KWORK),PGA(KFFIELDS,NPROMAG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJUMP, ILEN, IST, JLAT
INTEGER_M :: II,    JJ


!     ------------------------------------------------------------------

!*       1.    Reset to 0 outside truncation, Fourier transform.
!              -------------------------------------------------

DO JLAT=KGL1,KGL2
  IST=MIN(NLOEN(JLAT)+1,2*(NMEN(JLAT)+1)+1)
  ILEN=NLOEN(JLAT)+3-IST
  IJUMP=1

  DO JJ=1,ILEN
    DO II=1,KFIELDS
        PGA(II,IST+NSTABUF(JLAT)+JJ-1)=0.0
    ENDDO
  ENDDO

  CALL FFT99AD(PGA(1,NCIST(JLAT)),PWORK,&
   &TRIGS(1,JLAT),NFAX(1,JLAT),KFFIELDS,IJUMP,&
   &NLOEN(JLAT),KFIELDS,-1)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FTDIRAD



