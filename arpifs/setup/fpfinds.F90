SUBROUTINE FPFINDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,&
                   &KGPP,KFPGT1,KFLDGT1,KLEVGT1,KSDOGT1,KSDPGT1,&
                   &KAUX,KFPAUXB,KFLDAUX,KLEVAUX,KSDOAUX,KSDPAUX)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPXLEV, NUNDEFLD
USE YOMFPC   , ONLY : NFPDOM

#ifdef DOC

!**** *FPFINDS*  - Computes Full Post-Processing descriptors of dynamics

!     PURPOSE.
!     --------
!        To initialise each working array to describe post-processed fields ; 
!        if the descriptor is positive, the field is will be spectrally fitted ; 
!        if it is not, the field will not be spectrally fitted.


!**   INTERFACE.
!     ----------
!       *CALL* *FPFINDS*

!        EXPLICIT ARGUMENTS
!        --------------------


!        IMPLICIT ARGUMENTS
!        --------------------
!           YOM4FPOS YOMVPOS YOMAFN

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-11-08
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAUX
INTEGER_M :: KFLD
INTEGER_M :: KFPAUXB
INTEGER_M :: KFPGT1
INTEGER_M :: KGPP
INTEGER_M :: KLEV



CHARACTER*(*) CDFIELD
INTEGER_M :: KFLDGT1(KFPGT1),KFLDAUX(KFPAUXB)
INTEGER_M :: KLEVGT1(KFPGT1),KLEVAUX(KFPAUXB)
INTEGER_M :: KSDOGT1(KFPGT1),KSDOAUX(KFPAUXB)
INTEGER_M :: KSDPGT1(NFPDOM,KFPGT1),KSDPAUX(NFPDOM,KFPAUXB)
INTEGER_M :: KLVP(NFPXLEV)
INTEGER_M :: KSDO(NFPXLEV),KSDP(NFPDOM,NFPXLEV)


!*       1. INITIALIZE THE LIST OF FIELDS TO POST-PROCESS

IF(KFLD == NUNDEFLD .AND. NUNDEFLD /= 1) RETURN

IF (KFLD > 0) THEN
  CALL SUFPDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,&
   &KGPP,KFPGT1,KFLDGT1,KLEVGT1,KSDOGT1,KSDPGT1)
ELSEIF(KFLD < 0) THEN
  CALL SUFPDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,&
   &KAUX,KFPAUXB,KFLDAUX,KLEVAUX,KSDOAUX,KSDPAUX)
ENDIF


RETURN
END SUBROUTINE FPFINDS
