SUBROUTINE SUSPE0

!**** *SUSPE0*  - Initialize the spectral fields to 0.

!     Purpose.
!     --------
!           Initialize spectral fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUSPE0*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-14
!        Modified : 93-04-15 L.Labbe - Init spectral orography if LOROCTV
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen - Message Passing option added
!        Modified : 97-01-17 M.Janiskova - Iniatlize transmission coef.
!                                          for simplified radiation scheme
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!      -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFD2D    ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMSENS  , ONLY : LOROCTV
USE YOMMP    , ONLY : NPSP
USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,&
            &SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,&
            &SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,&
            &SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
USE YOMCT0   , ONLY : LRETC    ,LRETCFOU


IMPLICIT NONE


!      -----------------------------------------------------------------

!*       1.    Initialize spectral fields
!              ---------------------------

SPA3(:,:,:)=_ZERO_

IF(NPSP == 1)THEN
  IF(LOROCTV)THEN
    SPA2(:,1:NS2D)=_ZERO_
  ELSE
    SPA2(:,1:NFD2D)=_ZERO_
  ENDIF
ENDIF


!*       2.  Initialize transmission coefficients for simlpified
!            radiation scheme

! * storage in spectral coefficients.
IF (LRETC) THEN
  CALL SUSPECTC(SPRAB3C,SPRAB4C,SPRAB6C,&
   &SPRAB3N,SPRAB4N,SPRAB6N,&
   &SPRAT1C,SPRAT2C,SPRAT3C,SPRAT4C,SPRAT5C,&
   &SPRAT1N,SPRAT2N,SPRAT3N,SPRAT4N,SPRAT5N,&
   &SPCOR,SPAC)
ENDIF

! * storage in Fourier coefficients.
IF (LRETCFOU) THEN
  CALL SUSPECTCFOU
ENDIF

!      -----------------------------------------------------------------

RETURN
END SUBROUTINE SUSPE0
