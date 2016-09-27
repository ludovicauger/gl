#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE ESLEXTPOL(YDGEOMETRY,YDSL,KFLDSLB,KFIXFLD,KTYP,PB1A,KMASK2)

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
!        R. El Khatib 27-Jul-2016 periodic extension along Y in the case of Fullpos
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!! arp/ifs dependencies to be solved later (a copy of NSTENCILWIDE and LSLDEBUG could go in structure SL_STRUCT)
USE YOMMP0   , ONLY : LSLDEBUG, N_REGIONS_NS, NPRCIDS, NGPSET2PE, MY_REGION_EW

USE EINT_MOD , ONLY : SL_STRUCT
USE MPL_MODULE, ONLY : MPL_RECV, MPL_SEND, MPL_WAIT, JP_NON_BLOCKING_STANDARD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY) ,   INTENT(IN)   :: YDGEOMETRY
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(YDSL%NASLB1,KFLDSLB,1) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)   :: KMASK2(YDSL%NASLB1+YDGEOMETRY%YRDIM%NSTENCILWIDE*2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILFB, ILSB, IST, JFLD, JGLLOC, IENDE, JEXT, IRCV, ISND
INTEGER(KIND=JPIM) :: IREQRCV((YDSL%NSLWIDES+YDSL%NSLWIDEN)*KFLDSLB)
INTEGER(KIND=JPIM) :: IREQSND((YDSL%NSLWIDES+YDSL%NSLWIDEN)*KFLDSLB)
INTEGER(KIND=JPIM) :: IGLGLO, IGLSGLO, IGLSLOC, ICOUNT, JA, JGLCOMM, JGLSEND, IPE
LOGICAL :: LL_NEEDS_NORTH, LL_NEEDS_SOUTH, LL_HAS_NORTH, LL_HAS_SOUTH
REAL(KIND=JPRB) :: ZDUM(2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "check_sl_struct.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',0,ZHOOK_HANDLE)

ASSOCIATE(NSTENCILWIDE=>YDGEOMETRY%YRDIM%NSTENCILWIDE )
!     ------------------------------------------------------------------

IF (NSTENCILWIDE==3) THEN
  ! Code is valid for NSTENCILWIDE=2 only for the time being.
  CALL ABOR1(' ESLEXTPOL: NSTENCILWIDE=3 not yet implemented ')
ENDIF
IF (LSLDEBUG) THEN
  CALL ABOR1(' ESLEXTPOL: call to CHECK_SL_STRUCT not ready for plane geometry')
ENDIF

IF (YDSL%CVER=='FP') THEN

  CALL GSTATS(1133,0)

  !     ** Search through all latitudes within halo region.

  ILSB=YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN-YDSL%NFRSTLOFF
  ILFB=YDSL%MYLSTACTLAT +YDSL%NSLWIDES-YDSL%NFRSTLOFF

  IRCV=0
  ISND=0
  DO JGLLOC=ILSB,ILFB

    IGLGLO=JGLLOC+YDSL%NFRSTLOFF
    LL_NEEDS_NORTH=(IGLGLO <= 0)
    LL_NEEDS_SOUTH=(IGLGLO >= YDSL%NDGLG+1)

    LL_HAS_NORTH=(IGLGLO >= YDSL%NDGLG-YDSL%NSLWIDES)
    LL_HAS_SOUTH=(IGLGLO <= YDSL%NSLWIDEN)

    IF (LL_NEEDS_NORTH.OR.LL_NEEDS_SOUTH) THEN

      ! Cyclic
      IF (LL_NEEDS_NORTH) IGLSGLO=IGLGLO+YDSL%NDGLG
      IF (LL_NEEDS_SOUTH) IGLSGLO=IGLGLO-YDSL%NDGLG

      ! * Local view also required.

      IGLSLOC=IGLSGLO-YDSL%NFRSTLOFF

    !     ** If complete longitude present we correct for additional points
    !        required at start/finish for interpolation star.

      IF (YDSL%MYLSTACTLAT-YDSL%MYFRSTACTLAT+1 == YDSL%NDGLG) THEN
        IF (YDSL%NSLONL(JGLLOC) /= YDSL%NSLONL(IGLSLOC)) THEN
          CALL ABOR1('ESLEXTPOL : ERROR, GRID IS EXPECTED TO BE SYMMETRIC AT THIS POINT')
        ENDIF
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD)
        DO JFLD=1,KFLDSLB
          PB1A(YDSL%NSLOFF(JGLLOC)+1:YDSL%NSLOFF(JGLLOC)+YDSL%NSLONL(JGLLOC),JFLD,1)= &
           & PB1A(YDSL%NSLOFF(IGLSLOC)+1:YDSL%NSLOFF(IGLSLOC)+YDSL%NSLONL(IGLSLOC),JFLD,1)
        ENDDO
!$OMP END PARALLEL DO
      ELSE
        ! Communicate cyclic latitude rows along each B-set 
        ! determine which NS-task belongs each extra latitude row
        DO JA = 1, N_REGIONS_NS
          IF (YDGEOMETRY%YRMP%NFRSTLAT(JA) <= IGLSGLO .AND. IGLSGLO <= YDGEOMETRY%YRMP%NLSTLAT(JA)) THEN
            IPE=NGPSET2PE(JA,MY_REGION_EW)
            ! receive each extra longitude
            !write(0,*) 'eslextpol ', MYPROC, ' needs lat ',IGLSGLO, ' from ',IPE
            DO JFLD=1,KFLDSLB
              IRCV=IRCV+1
              CALL MPL_RECV(PB1A(YDSL%NSLOFF(JGLLOC)+1:YDSL%NSLOFF(JGLLOC)+YDSL%NSLONL(JGLLOC),JFLD,1), &
               & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
               & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=JFLD,CDSTRING='ESLEXTPOL')
            ENDDO
          ENDIF
        ENDDO
      ENDIF

    ELSEIF (LL_HAS_NORTH.OR.LL_HAS_SOUTH) THEN

      IF (YDSL%MYLSTACTLAT-YDSL%MYFRSTACTLAT+1 /= YDSL%NDGLG) THEN
        ! Communicate cyclic latitude rows along each B-set 
        IF (LL_HAS_NORTH) THEN
          DO JGLCOMM=0,-YDSL%NSLWIDEN+1,-1
            IF (IGLGLO == JGLCOMM+YDSL%NDGLG) THEN
              JGLSEND=IGLGLO-YDSL%NFRSTLOFF
              ! determine which NS-task needs that each extra latitude row
              DO JA = 1, N_REGIONS_NS
                ! There can't be less that 1 latitude row per task in this distribution.
                IF (YDGEOMETRY%YRMP%NFRSTLAT(JA) == 1) THEN
                  IPE=NGPSET2PE(JA,MY_REGION_EW)
                  ! send each extra latitude
                  !write(0,*) 'eslextpol: ', MYPROC, ' provides north lat ',IGLGLO, ' to ',IPE, 'dbg ',JGLCOMM,JGLSEND
                  DO JFLD=1,KFLDSLB
                    ISND=ISND+1
                    CALL MPL_SEND(PB1A(YDSL%NSLOFF(JGLSEND)+1:YDSL%NSLOFF(JGLSEND)+YDSL%NSLONL(JGLSEND),JFLD,1), &
                     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
                     & KDEST=NPRCIDS(IPE),KTAG=JFLD,CDSTRING='ESLEXTPOL')
                  ENDDO
                  EXIT
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDIF
        IF (LL_HAS_SOUTH) THEN
          DO JGLCOMM=YDSL%NDGLG+1,YDSL%NDGLG+YDSL%NSLWIDES
            IF (IGLGLO == JGLCOMM-YDSL%NDGLG) THEN
              JGLSEND=IGLGLO-YDSL%NFRSTLOFF
              ! determine which NS-task needs that each extra latitude row
              DO JA = 1, N_REGIONS_NS
                ! There can't be less that 1 latitude row per task in this distribution.
                IF (YDGEOMETRY%YRMP%NLSTLAT(JA) == YDSL%NDGLG) THEN
                  IPE=NGPSET2PE(JA,MY_REGION_EW)
                  ! send each extra latitude
                  !write(0,*) 'eslextpol: ', MYPROC, ' provides south lat ',IGLGLO, ' to ',IPE, 'dbg ',JGLCOMM,JGLSEND
                  DO JFLD=1,KFLDSLB
                    ISND=ISND+1
                    CALL MPL_SEND(PB1A(YDSL%NSLOFF(JGLSEND)+1:YDSL%NSLOFF(JGLSEND)+YDSL%NSLONL(JGLSEND),JFLD,1), &
                     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
                     & KDEST=NPRCIDS(IPE),KTAG=JFLD,CDSTRING='ESLEXTPOL')
                  ENDDO
                  EXIT
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDIF

    ENDIF

  ENDDO

  IF (IRCV > 0) CALL MPL_WAIT(ZDUM,KREQUEST=IREQRCV(1:IRCV),CDSTRING='ESLEXTPOL: WAIT FOR RECVS')

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP PARALLEL PRIVATE(JGLLOC,JFLD,IST,IEND)
!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (YDSL%NDLON == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-(NSTENCILWIDE-1)
      IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NDLON
      DO JFLD=1,KFLDSLB
        PB1A(IST +1,JFLD,1)=PB1A(IEND ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IST+2,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IST+3,JFLD,1)
      ENDDO
    ENDIF
  ENDDO
!$OMP END DO
!$OMP END PARALLEL

IF (ISND > 0) CALL MPL_WAIT(ZDUM,KREQUEST=IREQSND(1:ISND),CDSTRING='ESLEXTPOL: WAIT FOR SENDS')

  CALL GSTATS(1133,1)

ELSEIF (KTYP == 1) THEN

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
