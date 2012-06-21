SUBROUTINE FTINVAD(KGL1,KGL2,PGA,PWORK,KWORK,KFIELDS)

!**** *FTINVAD* - Inverse Fourier transform - adjoint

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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         ZERO - set part of array to zero
!         FFT99AD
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
!        =96-02-20= Lars Isaksen  Message Passing option added
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NPROMAG
USE YOMCT0   , ONLY : LMESSP
USE YOMFFT   , ONLY : TRIGS    ,NFAX
USE YOMGEM   , ONLY : NLOEN    ,NMEN
USE YOMSC2   , ONLY : NSTABUF  ,NCIST


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELDS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KWORK




REAL_B :: PWORK(KWORK),PGA(NPROMAG,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJUMP, ILEN, IST, JLAT


!     ------------------------------------------------------------------

!*       2.    MERIDIONAL EXTENSION
!              --------------------
IF (.NOT.LMESSP) THEN
  CALL EXTMERBAD(KGL1,KGL2,NPROMAG,KFIELDS,NDGSA,NDGEN,NSTABUF,NLOEN,PGA)
ENDIF


!     ------------------------------------------------------------------

!*       1.    RESET TO 0 OUTSIDE TRUNCATION, FOURIER TRANSFORM.
!              -------------------------------------------------

DO JLAT=KGL1,KGL2
  IST=MIN(NLOEN(JLAT)+1,2*(NMEN(JLAT)+1)+1)
  ILEN=NLOEN(JLAT)+3-IST
  IJUMP=NPROMAG

  CALL FFT99AD(PGA(NCIST(JLAT),1),PWORK,TRIGS(1,JLAT),&
   &NFAX(1,JLAT),1,NPROMAG,NLOEN(JLAT),KFIELDS,1)

  CALL ZERO(PGA(IST+NSTABUF(JLAT),1),ILEN,IJUMP,KFIELDS)
ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FTINVAD
