      SUBROUTINE SUEOPH

!**** *SUEOPH* - Routine to prepare input/output handling

!     Purpose.   To set uo common block YOMOP which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUEOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YOMOP and YOMOPC
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Radmila Bubnova GMAP/COMPAS stage *MICECO*

!     Modifications.
!     --------------
!        Original : 92-07-04
!        V. Ducrocq (92-07-06) lateral boundary coupling files names
!        R. El Khatib : 92-09-16 parameterization of trajectory file
!                       name in output
!        Modified by P. Le Moigne : 94-04-29 Subroutine SUEFRAME
!        J.Boutahar : 95-12-14 Introduction the NEDOM key
!ms      M.Siroka : 97-05-?? Incremental DFI for LELAM => new NBIAS name
!        R. El Khatib : 98-01-30  : "exact" majoration for MAXFIELD
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NMSMAX   ,
     &            NSMAX    ,NS3D     ,NS2D     ,NDGUNG   ,NDGUXG   ,
     &            NDLUNG   ,NDLUXG   ,NFGPUA
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NEDOM
      USE YOMCT0   , ONLY : CNMEXP   ,LARPEGEF ,LMESSP
      USE YOMCST   , ONLY : RDAY
      USE YOMOP    , ONLY : CFNSH    ,CFNTLSH  ,CFNGG    ,CFNISH   ,
     &            CFNIGG   ,CFNPL    ,CNMCA    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNFUN   ,CFNSNC   ,CFNIT0   ,CFNPT0   ,
     &            CFNHWF   ,CFNOPA   ,CFNDEP   ,CFNGSH   ,CFNGGG   ,
     &            CFNDDH   ,CFPATH   ,CFNBS    ,LINC     ,NLPATH   ,
     &            MAXFIELD
      USE YEMOP    , ONLY : CEFLS    ,CEFNLSH
      USE YOMGEM   , ONLY : VALH     ,VBH      ,VP00
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,
     &            ELX      ,ELY      ,EXWN     ,EYWN     ,EBETA    ,LMAP
      USE YOMLUN   , ONLY : NULNAM
      USE YOMDPHY  , ONLY : NGP
      USE YOMCFU   , ONLY : NFDCFU
      USE YOMXFU   , ONLY : NFDXFU
      USE YOMFPC   , ONLY : NFP3DF   ,NFP2DF  ,NFPPHY   ,NFPCFU   ,
     &            NFPXFU
      USE YOMFPG   , ONLY : NFPLEV

      IMPLICIT LOGICAL(L)
#include "namoph.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

      IF(LARPEGEF) THEN
        IF (.NOT.LMESSP) THEN
          MAXFIELD=1
        ELSE
          MAXFIELD=MAX(NS3D+NFGPUA,NFP3DF)*MAX(NFLEVG,NFPLEV)
     &            +MAX(NS2D,NFP2DF)  +MAX(NGP,NFPPHY)
     &            +MAX(NFDCFU,NFPCFU)+MAX(NFDXFU,NFPXFU)
          CALL SUARPIO(1)
        ENDIF
      ENDIF

!*       1.1  WORK FILES AND DIAGNOSTIC OUTPUT
      NLPATH=INDEX(CFPATH,' ')-1
      CFNSH  =CFPATH(1:NLPATH)//CNMEXP(1:4)//'0000'//'   '
      CFNTLSH='ICMTL'//CNMEXP(1:4)//'0000'//'   '
      CFNGG  ='ICMGG'//CNMEXP(1:4)//'0000'//'   '
      CFNRF  ='ICMRF'//CNMEXP(1:4)//'0000'//'   '
      CFNFUN ='ICMCF'//CNMEXP(1:4)//'0000'//'   '
      CFNSNC ='ICMSC'//CNMEXP(1:4)//'0000'//'   '
      CFNIT0 ='ICMD0'//CNMEXP(1:4)//'0000'//'   '
      CFNPT0 ='ICMS0'//CNMEXP(1:4)//'0000'//'   '
      CFNOPA ='ECMWF'//CNMEXP(1:4)//'0000'//'   '

!*       1.2  DIAGNOSTIC OUTPUT FILE NAMES
!*            PX: PRESSURE LEVEL, CONTROL VARIABLE
!*            MX: MODEL LEVEL, CONTROL VARIABLE
!*            MG: MODEL LEVEL, GRADIENT
!*            MD: MODEL LEVEL, DEPARTURES (for 151)
      CFNPL ='PX'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNAN ='MX'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNGR ='MG'//CNMEXP(1:4)//'000'//'+'//'0000'
      CFNDEP='MD'//CNMEXP(1:4)//'000'//'+'//'0000'

!*       1.3  HISTORY WITNESS FILE

      CFNHWF='hiwif'

!     ------------------------------------------------------------------

!*       2.    PREPARE INITIAL AND LBC DATA UNITS.
!              ----------------------------
!          2.1 INITIAL DATA units

      CFNISH='ICMSH'//CNMEXP(1:4)//'INIT'//'   '
      CFNIGG='ICMGG'//CNMEXP(1:4)//'INIT'//'   '
      CFNGSH='ICMSH'//CNMEXP(1:4)//'IMIN'//'   '
      CFNGGG='ICMGG'//CNMEXP(1:4)//'IMIN'//'   '
      CFNDDH='DHFTT'//CNMEXP(1:4)//'IMIN'//'   '
!ms
      CFNBS ='ICMSH'//CNMEXP(1:4)//'BIAS'//'   '
!ms
!       2.2  Lateral Boundary coupling data units

      CEFLS='ELSCF'//CNMEXP(1:4)//'COMP'//'    '
      CEFNLSH='ELSCF'//CNMEXP(1:4)//'ALBC'//'    '

!     ------------------------------------------------------------------

!*       3.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------

      CNMCA = 'CADRE.STANDARD.E'
      LLGARD = .TRUE.
      INSMAX=MIN(NMSMAX,NSMAX)
      IF (INSMAX.LE.11) THEN
        ISTRON=MAX(0,INSMAX-1)
      ELSE
        ISTRON=10
      ENDIF

      CALL SUEFRAME(CNMCA,EBETA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,
     &                    LLGARD,NROTEQ,ELONR,ELATR,ELON1,ELAT1,
     &                    ELON2,ELAT2,ELON0,ELAT0,ERPK,NSOTRP,
     &                    NGIV0,ELX,ELY,EDELX,EDELY,EXWN,EYWN,
     &                    NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,
     &                    NFLEVG,VP00,VALH,VBH,NEDOM,ISTRON)

!     ------------------------------------------------------------------

!*       4.    INITIALISE INCREMENTAL SWITCH
!              -----------------------------
      LINC=.FALSE.
      CALL POSNAM(NULNAM,'NAMOPH')
      READ(NULNAM,NAMOPH)

      RETURN
      END SUBROUTINE SUEOPH
