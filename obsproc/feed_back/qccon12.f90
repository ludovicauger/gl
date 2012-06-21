      SUBROUTINE QCCON12(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
     &                   PCMAREP,KCMAREP,
     &                   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                   LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE QCCON12 - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM Q/C
!                          CONSTANTS 1 AND 2

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM QUALITY CONTROL CONSTANTS 1 AND 2

!**   INTERFACE
!     ---------

!        CALL QCCON12(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
!                     PCMAREP,KCMAREP,
!                     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                     LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENERAL APPLICATION
!           PAPLQCC  = ANALYSIS QC CONSTANTS 1 AND 2
!           LDNWBITM = NEW BIT MAP SWITCH
!           PCMAREP  = CMA REPORT
!           KCMAREP  = CMA REPORT
!           KTDLSTO  = ARRAY OF BUFR DESCRIPTORS
!           KTDLEN   = LEN. OF KTDLSTO
!           KTDPOS   = CURRENT POSITION IN KTDLSTO
!           PVALO    = ARRAY OF BUFR VALUES
!           KVLEN    = LEN. OF PVALO
!           KVPOS    = CURRENT POSITION IN PVALO
!           KAPOS    = ARRAY OF POINTERS TO COF/CMA VARIABLES
!           KAVAR    = LEN. OF KAPOS
!           LDDELAY  = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                       DELAYED DESCRIPTOR REPLICACTION FACTOR,
!                      INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA    = ARRAY OF DELAYED DATA DECRIPTOR FACTORS
!           KDLEN    = LEN. OF KDATA
!                      (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDPOS    = CURRENT POSITION IN KDATA
!           LDPSVAR  = .TRUE. IF Ps A GENUINE ANALASIS VARIABLE
!           KPPOS    = POSITION OF PRESSURE BODY

!        QCCON12 IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        BRANCH OFF TO NEW/OLD STYLE ROUTINES

!     EXTERNALS
!     ---------

!        QCCON12N - NEW STYLE
!        QCCON12O - OLD STYLE

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMFDBAC , ONLY : LNEWQCCO
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PVALO  (KVLEN )

     & ,PCMAREP(NMXCRL)

!-----------------------------------------------------------------------

      INTEGER
     & KTDLSTO(KTDLEN)   ,   KAPOS(KAVAR)   ,   KDATA(KDLEN)

     & ,KCMAREP(NMXCRL)

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             BRANCH OFF
!                       ----------


!*          1.1         NEW STYLE

      IF(LNEWQCCO)      THEN
        CALL QCCON12N(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)

!*          1.2         OLD STYLE

      ELSE
        CALL QCCON12O(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE QCCON12
