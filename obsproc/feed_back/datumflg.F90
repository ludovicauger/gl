SUBROUTINE DATUMFLG(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
                    &PCMAREP,KCMAREP,&
                    &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
                    &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
                    &LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE DATUMFLG - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM Q/C
!                           FLAGS

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM QUALITY CONTROL FLAGS.

!**   INTERFACE
!     ---------

!        CALL DATUMFLG(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,
!                      PCMAREP,KCMAREP,
!                      KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                      KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                      LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENERAL APPLICATION
!           PAPLFLG  = ANALYSIS QC FLAGS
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

!        DATUMFLG IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        APPROPIRIATE FLAG ROUTINES ARE CALLED.

!     EXTERNALS
!     ---------

!        DATUMFIF - FINAL FLAG
!        DATUMFGF - FIRST GUESS FLAG
!        DATUMDCF - DEPARTURE FLAG
!        DATUMANF - ANLYSIS FLAG
!        DATUMBLF - BLACKLIST FLAG

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXCRL
USE YOMFDBAC , ONLY : LFBDFGFL ,LFBDANFL ,LFBDBLFL ,LFBDDEFL ,LFBDFIFL
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KAVAR
INTEGER(KIND=JPIM) :: KDLEN
INTEGER(KIND=JPIM) :: KDPOS
INTEGER(KIND=JPIM) :: KPPOS
INTEGER(KIND=JPIM) :: KTDLEN
INTEGER(KIND=JPIM) :: KTDPOS
INTEGER(KIND=JPIM) :: KVLEN
INTEGER(KIND=JPIM) :: KVPOS

!     DUMMY LOGICAL SCALARS
LOGICAL LDDELAY
LOGICAL LDNWBITM
LOGICAL LDPSPRE
LOGICAL LDPSVAR

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PAPLFLG
REAL(KIND=JPRB) :: PAPLIC
REAL(KIND=JPRB) :: PCENTRE

REAL(KIND=JPRB) ::PVALO  (KVLEN ),PCMAREP(NMXCRL)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::&
 &KTDLSTO(KTDLEN)   ,   KAPOS(KAVAR)   ,   KDATA(KDLEN)&

 &,KCMAREP(NMXCRL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             INITIALISE PROCESSING
!                       ---------------------

!*
!-----------------------------------------------------------------------

!        2.             BUFR DESCRIPTORS/VALUES FOR FINAL FLAGS
!                       ---------------------------------------

IF(LFBDFIFL)    THEN
  CALL DATUMFIF(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR FIRST GUESS FLAG
!                       --------------------------------------------

IF(LFBDFGFL)    THEN
  CALL DATUMFGF(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             BUFR DESCRIPTORS/VALUES FOR DEPARTURE FLAG
!                       ------------------------------------------

IF(LFBDDEFL)    THEN
  CALL DATUMDCF(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        5.             BUFR DESCRIPTORS/VALUES FOR ANALYSIS FLAG
!                       -----------------------------------------

IF(LFBDANFL)    THEN
  CALL DATUMANF(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        6.             BUFR DESCRIPTORS/VALUES FOR BLACKLIST FLAG
!                       ------------------------------------------

IF(LFBDBLFL)    THEN
  CALL DATUMBLF(PCENTRE,PAPLIC,PAPLFLG,LDNWBITM,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,&
   &KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,&
   &LDPSVAR,LDPSPRE,KPPOS)
ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

RETURN
END SUBROUTINE DATUMFLG
