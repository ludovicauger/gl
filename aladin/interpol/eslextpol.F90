#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE ESLEXTPOL(YDDIM,YDSL,KFLDSLB,KFIXFLD,KTYP,PB1A,KMASK2)

!****-------------------------------------------------------------------
!**** *ESLEXTPOL* - Communication for horizontal interpolations: 
!                     Special Bound. treatment

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL(...)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!        - YDSL       : SL_STRUCT definition
!        - KFLDSLB    : number of fields.
!        - KFIXFLD    : description of 'fixed' fields (to be processed)
!        - KTYP       : type of communication.
!                       KTYP=1: equivalent of the CY35 version of ESLEXTPOL
!                       KTYP=2: equivalent of the CY35 version of ESLEXTPOL2
!                       KTYP=3: equivalent of the CY35 version of ESLEXTPOL1

!        INPUT/OUTPUT:
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        OPTIONAL OUTPUT:
!        - KMASK2     : Mask2 for on demand-comms (should be present if KTYP=3).

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about distributed memory.

!     Author.
!     -------
!      Martin Janousek 

!     Modifications.
!     --------------
!        Original : 01-03-16 (merge of ESLEXTPOL and SLEXTPOL1)
!        Modified : R. Ajjaji - 03-05-19 - correct OpenMP directives for IBM
!        M. Janousek+G. Radnoti: 03-09-11 : b-level fix: copy instead of using
!             halo values at east and west border
!        G. Radnoti: 23-09-23: phase up to ARPEGE/IFS slextpol:
!             I intentionally kept even the arguments necessary only
!             for ARPE./IFS  to keep the code close to its parent,
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   08-Oct-2004 Phasing CY29
!        O.Spaniel     22-02-2006 Phasing CY31
!        K.Yessad      23-09-2008 Unified version
!        G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        R. El Khatib  16-Feb-2012 Bugfix for B-level distribution : 
!                      extra SL-row on the left side starts at 0, not 1.
!        A. Bogatchev 15-04-2013 LSLDEBUG => YOMMP0
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!! arp/ifs dependencies to be solved later (a copy of NSTENCILWIDE and LSLDEBUG could go in structure SL_STRUCT)
USE YOMMP0   , ONLY : LSLDEBUG

USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(YDSL%NASLB1,KFLDSLB,1) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)   :: KMASK2(YDSL%NASLB1+YDDIM%NSTENCILWIDE*2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILFB, ILSB, IST, JFLD, JGLLOC, IENDE, JEXT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "check_sl_struct.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',0,ZHOOK_HANDLE)

ASSOCIATE(NSTENCILWIDE=>YDDIM%NSTENCILWIDE )
!     ------------------------------------------------------------------

IF (NSTENCILWIDE==3) THEN
  ! Code is valid for NSTENCILWIDE=2 only for the time being.
  CALL ABOR1(' ESLEXTPOL: NSTENCILWIDE=3 not yet implemented ')
ENDIF
IF (LSLDEBUG) THEN
  CALL ABOR1(' ESLEXTPOL: call to CHECK_SL_STRUCT not ready for plane geometry')
ENDIF

IF (KTYP == 1) THEN

  ! KTYP=1: equivalent of the old ESLEXTPOL (no mask required).

  CALL GSTATS(1133,0)

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(YDSL%NDGSAG,YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN)-YDSL%NFRSTLOFF
  ILFB=MIN(YDSL%NDGUXG,YDSL%MYLSTACTLAT +YDSL%NSLWIDES)-YDSL%NFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND,IENDE)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NDLUXG
      IENDE=YDSL%NSLOFF(JGLLOC)+YDSL%NSLONL(JGLLOC)
      DO JFLD=1,KFLDSLB
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        DO JEXT=IEND,IENDE+1
           PB1A(JEXT+1,JFLD,1)=PB1A(IEND,JFLD,1)
        ENDDO
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=1,KFLDSLB
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= YDSL%NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= YDSL%NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+YDSL%NDLUXG
      DO JFLD=1,KFLDSLB
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
    ENDIF
  ENDDO
!$OMP END DO

!$OMP END PARALLEL

  CALL GSTATS(1133,1)

ELSEIF (KTYP == 2) THEN

  ! KTYP=2: equivalent of the old ESLEXTPOL2 (no mask required).

  CALL GSTATS(1131,0)

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(YDSL%NDGSAG,YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN)-YDSL%NFRSTLOFF
  ILFB=MIN(YDSL%NDGUXG,YDSL%MYLSTACTLAT +YDSL%NSLWIDES)-YDSL%NFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NDLUXG
      DO JFLD=1,KFIXFLD(1)-1
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      DO JFLD=KFIXFLD(2)+1,KFLDSLB
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=1,KFIXFLD(1)-1
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
      DO JFLD=KFIXFLD(2)+1,KFLDSLB
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= YDSL%NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= YDSL%NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+YDSL%NDLUXG
      DO JFLD=1,KFIXFLD(1)-1
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      DO JFLD=KFIXFLD(2)+1,KFLDSLB
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
    ENDIF
  ENDDO
!$OMP END DO

!$OMP END PARALLEL

  CALL GSTATS(1131,1)

ELSEIF (KTYP == 3) THEN

  ! KTYP=3: equivalent of the old ESLEXTPOL1 and ESLEXTPOL1A
  !  (on-demand communications); requires the calculation of KMASK2.

  CALL GSTATS(1834,0)

  IF (PRESENT(KMASK2)) KMASK2(1:YDSL%NASLB1)=0

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(YDSL%NDGSAG,YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN)-YDSL%NFRSTLOFF
  ILFB=MIN(YDSL%NDGUXG,YDSL%MYLSTACTLAT +YDSL%NSLWIDES)-YDSL%NFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NDLUXG
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IEND)=1
      IF (PRESENT(KMASK2)) KMASK2(IST+2)=1
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IST+1)=1
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= YDSL%NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= YDSL%NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+YDSL%NDLUXG
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IEND)=1
    ENDIF
  ENDDO
!$OMP END DO

!$OMP END PARALLEL

  CALL GSTATS(1834,1)

ENDIF

!????? ky: is this call valid for plane geometry too ?????
IF( LSLDEBUG) CALL CHECK_SL_STRUCT(YDSL,'ESLEXTPOL')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',1,ZHOOK_HANDLE)
END SUBROUTINE ESLEXTPOL
