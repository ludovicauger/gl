      SUBROUTINE DATUMEST(PCENTRE,PAPLIC,
     &                    PAPLFIE,PAPLOBE,PAPLPEE,PAPLREE,PAPLFGE,
     &                    LDNWBITM,
     &                    PCMAREP,KCMAREP,
     &                    KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                    KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                    LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE DATUMEST - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM
!                           ERROR STATISTICS

!        D. VASILJEVIC   ECMWF     25/3/97

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM ERROR STATISTICS.

!**   INTERFACE
!     ---------

!        CALL DATUMEST(PCENTRE,PAPLIC,
!                      PAPLFIE,PAPLOBE,PAPLPEE,PAPLREE,PAPLFGE,
!                      LDNWBITM,
!                      PCMAREP,KCMAREP,
!                      KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                      KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                      LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENERAL APPLICATION
!           PAPLFIE  = FINAL OBS. ERROR CODE
!           PAPLOBE  = PRESCRIBED OBS. ERROR CODE
!           PAPLPEE  = PERSISTENCE ERROR CODE 
!           PAPLREE  = REPRESENTATIVNESS ERROR CODE
!           PAPLFGE  = FIRST GUESS ERROR CODE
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

!        DATUMEST IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        APPROPIRIATE ERROR STATISTICS ROUTINES ARE CALLED.

!     EXTERNALS
!     ---------

!        DATUMFIE - FINAL OBS. ERROR
!        DATUMFGE - FIRST GUESS ERROR
!        DATUMOBE - OBSERVATION ERROR
!        DATUMPEE - PERSISTENCE ERROR
!        DATUMREE - REPRESENTATIVNESS ERROR

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMFDBAC , ONLY : LFBDFIER ,LFBDOBER ,LFBDPEER ,LFBDREER ,
     &            LFBDFGER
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

!        1.             INITIALISE PROCESSING
!                       ---------------------

!*
!-----------------------------------------------------------------------

!        2.             BUFR DESCRIPTORS/VALUES FOR FINAL OBS. ERROR
!                       --------------------------------------------

      IF(LFBDFIER)    THEN
        CALL DATUMFIE(PCENTRE,PAPLIC,PAPLFIE,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR OBS. ERROR
!                       --------------------------------------

      IF(LFBDOBER)    THEN
        CALL DATUMOBE(PCENTRE,PAPLIC,PAPLOBE,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             BUFR DESCRIPTORS/VALUES FOR PERS. ERROE
!                       ---------------------------------------

      IF(LFBDPEER)    THEN
        CALL DATUMPEE(PCENTRE,PAPLIC,PAPLPEE,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             BUFR DESCRIPTORS/VALUES FOR REPRES. ERROR
!                       -----------------------------------------

      IF(LFBDREER)    THEN
        CALL DATUMREE(PCENTRE,PAPLIC,PAPLREE,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.             BUFR DESCRIPTORS/VALUES FOR FG. ERROR
!                       -------------------------------------

      IF(LFBDFGER)    THEN
        CALL DATUMFGE(PCENTRE,PAPLIC,PAPLFGE,LDNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE DATUMEST
