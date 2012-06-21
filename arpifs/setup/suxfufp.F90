SUBROUTINE SUXFUFP


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NSTOP
USE YOMAFN   , ONLY : CNXTCC   ,CNX10U   ,CNX10V   ,CNX2T    ,&
            &CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,&
            &CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,CNXCVU   ,&
            &CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,CNXTUV   ,&
            &CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,CNXLSP   ,&
            &CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,CNXSTR   ,&
            &CNXTSR   ,CNXTTR   ,CNXX2HU  ,CNXN2HU  ,&
            &CNX10FF  ,CNXCAPE  ,CNXMOCO  ,CNXCLPH  ,CNXGUST  ,&
            &TFP_TX   ,TFP_TN   ,TFP_CAPE ,TFP_HUN  ,TFP_HUX  ,&
            &CNXUGST  ,CNXVGST
USE YOMFPC   , ONLY : CFPXFU   ,NFPXFU   ,CFP2DF   ,NFP2DF   ,NFPCAPE
USE YOMXFU   , ONLY : LXFU     ,LREAXFU  ,LXTRD    ,LXTRC    ,LXTTCLS  ,&
           &LXTRT    ,LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,LXQCLS   ,&
           &LXICV    ,LXCLP    ,LXGST    ,LXTGST   ,LXNEBTT  ,LXNEBPA  ,&
           &LXCLS    ,LXHHCLS

#ifdef DOC

!**** *SUXFUFP*  - INITIALIZE INSTANTANEOUS FLUXES SWITCHES FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        Modify default values to allow post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUXFUFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC
!        YOMXFU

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
!        ORIGINAL : 94-04-08
!    R. El Khatib : 00-03-22 Support for convection indexes + PBL calculation out of the model
!    R. El Khatib : 00-03-22 Remove redundant fields
!    R. El Khatib : 01-04-23 LXQCLS, LXTTCLS,LXHHCLS
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

CHARACTER CLMARK*39

!     LOCAL INTEGER SCALARS
INTEGER_M :: IU10, IUBL, IUCV, IUGW, IUTU, IV10, IVBL, IVCV, IVGW, IVTU, JFLD

!     ------------------------------------------------------------------

!*       1. MODIFY DEFAULT VALUES
!           ---------------------

IF (NFPXFU > 0) THEN

  LXFU=.TRUE.

  IU10=0
  IV10=0
  IUCV=0
  IVCV=0
  IUTU=0
  IVTU=0
  IUGW=0
  IVGW=0
  IUBL=0
  IVBL=0

  DO JFLD=1,NFPXFU
    IF     (CFPXFU(JFLD) == CNXTCC) THEN
      LXNEBTT=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNX10U) THEN
      LXCLS=.TRUE.
      IU10=1
    ELSEIF (CFPXFU(JFLD) == CNX10V) THEN
      LXCLS=.TRUE.
      IV10=1
    ELSEIF (CFPXFU(JFLD) == CNX2T ) THEN
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNX2SH) THEN
      LXQCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNX2RH) THEN
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCCC) THEN
      LXNEBPA=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXHCC) THEN
      LXNEBPA=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXMCC) THEN
      LXNEBPA=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXLCC) THEN
      LXNEBPA=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXX2T) THEN
      LXTTCLS=.TRUE.
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXN2T) THEN
      LXTTCLS=.TRUE.
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXX2HU) THEN
      LXHHCLS=.TRUE.
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXN2HU) THEN
      LXHHCLS=.TRUE.
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXC  ) THEN
      LXNEB=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCVU) THEN
      LXTRC=.TRUE.
      IUCV=1
    ELSEIF (CFPXFU(JFLD) == CNXCVV) THEN
      LXTRC=.TRUE.
      IVCV=1
    ELSEIF (CFPXFU(JFLD) == CNXCVQ) THEN
      LXTRC=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCVS) THEN
      LXTRC=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXTUU) THEN
      LXTRT=.TRUE.
      IUTU=1
    ELSEIF (CFPXFU(JFLD) == CNXTUV) THEN
      LXTRT=.TRUE.
      IVTU=1
    ELSEIF (CFPXFU(JFLD) == CNXTUQ) THEN
      LXTRT=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXTUS) THEN
      LXTRT=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXGDU) THEN
      LXTRD=.TRUE.
      IUGW=1
    ELSEIF (CFPXFU(JFLD) == CNXGDV) THEN
      LXTRD=.TRUE.
      IVGW=1
    ELSEIF (CFPXFU(JFLD) == CNXLSP) THEN
      LXPLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCP ) THEN
      LXPLC=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXLSS) THEN
      LXPLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCSF) THEN
      LXPLC=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXSSR) THEN
      LXR=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXSTR) THEN
      LXR=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXTSR) THEN
      LXR=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXTTR) THEN
      LXR=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNX10FF) THEN
      LXCLS=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCAPE) THEN
      LXICV=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXMOCO) THEN
      LXICV=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXCLPH) THEN
      LXCLP=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXGUST) THEN
      LXGST=.TRUE.
    ELSEIF (CFPXFU(JFLD) == CNXUGST) THEN
      LXTGST=.TRUE.
      IUBL=1
    ELSEIF (CFPXFU(JFLD) == CNXVGST) THEN
      LXTGST=.TRUE.
      IVBL=1
    ELSE
      CLMARK=CFPXFU(JFLD)//' NOT FOUND '
      WRITE(NULERR,*) CLMARK
    ENDIF
  ENDDO
  IF ((IU10 /= IV10).OR.&
   &(IUTU /= IVTU).OR.&
   &(IUBL /= IVBL).OR.&
   &(IUGW /= IVGW).OR.&
   &(IUCV /= IVCV)) THEN
    CALL ABOR1('U AND V COMPONENTS ARE BOTH NECESSARY !')
  ENDIF
ENDIF

! Tcls,RHcls must be read if Cape is computed from PBL fields : 
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_CAPE%CLNAME .AND. NFPCAPE==4) THEN
    LXFU=.TRUE.
    LXCLS=.TRUE.
    EXIT
  ENDIF
ENDDO
! Tn, Tx, Tcls must be read (to compute increments) if Tn,Tx are recomputed : 
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_TX%CLNAME .OR. &
     &CFP2DF(JFLD)==TFP_TN%CLNAME) THEN
    LXFU=.TRUE.
    LXTTCLS=.TRUE.
    LXCLS=.TRUE.
    EXIT
  ENDIF
ENDDO
! HUn,HUx, HUcls must be read (to compute increments) if HUn,HUx are recomputed :
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_HUX%CLNAME .OR. &
     &CFP2DF(JFLD)==TFP_HUN%CLNAME) THEN
    LXFU=.TRUE.
    LXHHCLS=.TRUE.
    LXCLS=.TRUE.
    EXIT
  ENDIF
ENDDO

IF (LXFU.AND.NSTOP == 0) THEN
  LREAXFU=.TRUE.
ENDIF


RETURN
END SUBROUTINE SUXFUFP
