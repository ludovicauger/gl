SUBROUTINE DATUMEST(PCENTRE,PAPLIC,&
                    &PAPLFIE,PAPLOBE,PAPLPEE,PAPLREE,PAPLFGE,&
                    &LDNWBITM,&
                    &PCMAREP,KCMAREP,&
                    &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
                    &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
                    &LDPSVAR,LDPSPRE,KPPOS)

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


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXCRL
USE YOMFDBAC , ONLY : LFBDFIER ,LFBDOBER ,LFBDPEER ,LFBDREER ,LFBDFGER
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
            &NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,&
            &NSCATT   ,NRARAD
USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAVAR
INTEGER_M :: KDLEN
INTEGER_M :: KDPOS
INTEGER_M :: KPPOS
INTEGER_M :: KTDLEN
INTEGER_M :: KTDPOS
INTEGER_M :: KVLEN
INTEGER_M :: KVPOS

!     DUMMY LOGICAL SCALARS
LOGICAL LDDELAY
LOGICAL LDNWBITM
LOGICAL LDPSPRE
LOGICAL LDPSVAR

!     DUMMY REAL SCALARS
REAL_B :: PAPLFGE
REAL_B :: PAPLFIE
REAL_B :: PAPLIC
REAL_B :: PAPLOBE
REAL_B :: PAPLPEE
REAL_B :: PAPLREE
REAL_B :: PCENTRE

REAL_B ::PVALO  (KVLEN ),PCMAREP(NMXCRL)


!-----------------------------------------------------------------------

INTEGER_M ::&
 &KTDLSTO(KTDLEN)   ,   KAPOS(KAVAR)   ,   KDATA(KDLEN)&

 &,KCMAREP(NMXCRL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICCTYP, ICOTYP, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PAPBIAS, PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             INITIALISE PROCESSING
!                       ---------------------

!       Establish observation type and CMA code type
ICOTYP = PCMAREP(NCMOTP)
ICCTYP = IBITS(KCMAREP(NCMOCH),NCDTBP,NCDTOC )
!*
!-----------------------------------------------------------------------


!        2.             BUFR DESCRIPTORS/VALUES FOR FINAL OBS. ERROR
!                       --------------------------------------------

IF(LFBDFIER)    THEN
  CALL DATUMFIE(PCENTRE,PAPLIC,PAPLFIE,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR OBS. ERROR
!                       --------------------------------------

IF(LFBDOBER)    THEN
  CALL DATUMOBE(PCENTRE,PAPLIC,PAPLOBE,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             BUFR DESCRIPTORS/VALUES FOR PERS. ERROE
!                       ---------------------------------------

IF(LFBDPEER)    THEN
  CALL DATUMPEE(PCENTRE,PAPLIC,PAPLPEE,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        5.             BUFR DESCRIPTORS/VALUES FOR REPRES. ERROR
!                       -----------------------------------------

IF(LFBDREER)    THEN
  CALL DATUMREE(PCENTRE,PAPLIC,PAPLREE,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        6.             BUFR DESCRIPTORS/VALUES FOR FG. ERROR
!                       -------------------------------------

IF(LFBDFGER)    THEN
  CALL DATUMFGE(PCENTRE,PAPLIC,PAPLFGE,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------
!        2.0  BUFR DESCRIPTORS/VALUES FOR BIAS (currently only for 1c data)
!             -------------------------------------------------------------

IF(ICCTYP == NGTHRB)    THEN
  PAPBIAS=39.0_JPRB
  CALL DATUMBIAS(PCENTRE,PAPLIC,PAPBIAS,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF


!        7.             RETURN
!                       ------

RETURN
END SUBROUTINE DATUMEST
