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
!        R. El Khatib 25-Jan-2017 bugfix for extreme NS distribution:
!                     extra rows should not be sent from the halo of a task : they should be actual rows.
!        R. El Khatib 21-Nov-2018 portability fix : reduce the maximum number of tag used
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!! arp/ifs dependencies to be solved later (a copy of NSTENCILWIDE and LSLDEBUG could go in structure SL_STRUCT)
USE YOMMP0   , ONLY : LSLDEBUG, N_REGIONS_NS, NPRCIDS, NGPSET2PE, N_REGIONS_EW, MYPROC, NPROC, MY_REGION_NS, MY_REGION_EW

USE EINT_MOD , ONLY : SL_STRUCT
USE MPL_MODULE, ONLY : MPL_RECV, MPL_SEND, MPL_WAIT, JP_NON_BLOCKING_STANDARD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY) ,   INTENT(IN)   :: YDGEOMETRY
TYPE(SL_STRUCT),   INTENT(IN)   :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(YDSL%NASLB1,KFLDSLB,1) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)   :: KMASK2(YDSL%NASLB1+YDGEOMETRY%YRDIM%NSTENCILWIDE*2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILFB, ILSB, IST, JFLD, JGLLOC, IENDE, JEXT, IRCV, ISND, ITAG
INTEGER(KIND=JPIM), ALLOCATABLE :: IREQRCV(:), IREQSND(:), ISLONL(:,:), ISLSTA(:,:), IGLTAG(:)
INTEGER(KIND=JPIM) :: IGLGLO, ICOUNT, JA, IGLCOMM, IPE, JB, IOFFB, ILENB
LOGICAL :: LL_NEEDS_NORTH, LL_NEEDS_SOUTH, LL_HAS_NORTH, LL_HAS_SOUTH
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: IGPLOC1, IGPLOC2, IGPCOM1, IGPCOM2, JGLG

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',0,ZHOOK_HANDLE)

ASSOCIATE(NSTENCILWIDE=>YDGEOMETRY%YRDIM%NSTENCILWIDE )
!     ------------------------------------------------------------------

IF (NSTENCILWIDE==3) THEN
  ! Code is valid for NSTENCILWIDE=2 only for the time being.
  CALL ABOR1(' ESLEXTPOL: NSTENCILWIDE=3 not yet implemented ')
ENDIF

IF (YDSL%CVER=='FP') THEN

  CALL GSTATS(1133,0)

  !     ** Search through all latitudes within halo region.

  ILSB=YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN-YDSL%NFRSTLOFF
  ILFB=YDSL%MYLSTACTLAT +YDSL%NSLWIDES-YDSL%NFRSTLOFF

  ! First part : find how many gridpoints on each B-set

  ALLOCATE(ISLONL(-YDSL%NSLWIDEN:YDSL%NDGLG+YDSL%NSLWIDES,N_REGIONS_EW))
  ALLOCATE(IGLTAG(-YDSL%NSLWIDEN:YDSL%NDGLG+YDSL%NSLWIDES))
  ISLONL(:,:)=0
  ! Officially the maximum number of tags is limited. To reduce its value here, increment a global latitude tag
  ! only for global latitudes actually exchanged.
  IGLTAG(:)=HUGE(1_JPIM)
  DO JGLG=1,YDSL%NSLWIDEN
    IGLTAG(JGLG)=JGLG
  ENDDO
  DO JGLG=YDSL%NDGLG+1-YDSL%NSLWIDES,YDSL%NDGLG
    IGLTAG(JGLG)=JGLG-YDSL%NDGLG+YDSL%NSLWIDES+YDSL%NSLWIDEN
  ENDDO

  ALLOCATE(IREQRCV(NPROC*(YDSL%NDGLG+YDSL%NSLWIDES+YDSL%NSLWIDEN)))
  ALLOCATE(IREQSND(NPROC*(YDSL%NDGLG+YDSL%NSLWIDES+YDSL%NSLWIDEN)))

  ! Exchange info on actual latitudes (to get)
  IRCV=0
  ISND=0
  DO JGLLOC=ILSB,ILFB

    IGLGLO=JGLLOC+YDSL%NFRSTLOFF

    LL_NEEDS_NORTH=(IGLGLO <= 0)
    LL_NEEDS_SOUTH=(IGLGLO >= YDSL%NDGLG+1)
    LL_HAS_NORTH=(IGLGLO >= YDSL%NDGLG+1-YDSL%NSLWIDES .AND. IGLGLO <= YDSL%MYLSTACTLAT)
    LL_HAS_SOUTH=(IGLGLO <= YDSL%NSLWIDEN .AND. IGLGLO >= YDSL%MYFRSTACTLAT)

    IF (LL_NEEDS_NORTH.OR.LL_NEEDS_SOUTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to get
      IF (LL_NEEDS_NORTH) THEN
        IGLCOMM=IGLGLO+YDSL%NDGLG
      ELSEIF (LL_NEEDS_SOUTH) THEN
        IGLCOMM=IGLGLO-YDSL%NDGLG
      ENDIF
      ITAG=IGLCOMM
      DO JA = 1, N_REGIONS_NS
        IF (YDGEOMETRY%YRMP%NFRSTLAT(JA) <= IGLCOMM .AND. IGLCOMM <= YDGEOMETRY%YRMP%NLSTLAT(JA)) THEN
          DO JB=1,N_REGIONS_EW
            IPE=NGPSET2PE(JA,JB)
            IRCV=IRCV+1
            !write(0,*) 'xxx ', MYPROC, ' recvs lat ',IGLCOMM, 'for lat ', IGLGLO,'  from ', IPE, 'tag ',IGLCOMM
            CALL MPL_RECV(ISLONL(IGLCOMM,JB), &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
             & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
          ENDDO
          EXIT
        ENDIF
      ENDDO
    ELSEIF (LL_HAS_NORTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO-YDSL%NDGLG
      JA=1
      ITAG=IGLGLO
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        ISND=ISND+1
        !write(0,*) 'xNx ', MYPROC, ' sends lat ',IGLGLO, 'for lat ',IGLCOMM,' to ',IPE, 'tag&
        !&',IGLGLO,YDSL%NDGLG,YDSL%NSLWIDES,YDSL%NFRSTLOFF,JGLLOC,ILSB,ILFB
        CALL MPL_SEND(YDSL%NSLONL(JGLLOC), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
         & KDEST=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
      ENDDO
    ELSEIF (LL_HAS_SOUTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO+YDSL%NDGLG
      JA=N_REGIONS_NS
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        ISND=ISND+1
        !write(0,*) 'xSx ', MYPROC, ' sends lat ',IGLGLO, 'for lat ',IGLCOMM,' to ',IPE, 'tag ',IGLGLO
        CALL MPL_SEND(YDSL%NSLONL(JGLLOC), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
         & KDEST=NPRCIDS(IPE),KTAG=IGLGLO,CDSTRING='ESLEXTPOL')
      ENDDO
    ENDIF
  ENDDO
  IF (IRCV > 0) CALL MPL_WAIT(IREQRCV(1:IRCV),CDSTRING='ESLEXTPOL: WAIT FOR RECVS')
  IF (ISND > 0) CALL MPL_WAIT(IREQSND(1:ISND),CDSTRING='ESLEXTPOL: WAIT FOR SENDS')

  ! Exchange info on extra latitudes (to feed)
  IRCV=0
  ISND=0
  DO JGLLOC=ILSB,ILFB
    IGLGLO=JGLLOC+YDSL%NFRSTLOFF
    LL_NEEDS_NORTH=(IGLGLO <= 0)
    LL_NEEDS_SOUTH=(IGLGLO >= YDSL%NDGLG+1)
    LL_HAS_NORTH=(IGLGLO >= YDSL%NDGLG+1-YDSL%NSLWIDES .AND. IGLGLO <= YDSL%MYLSTACTLAT)
    LL_HAS_SOUTH=(IGLGLO <= YDSL%NSLWIDEN .AND. IGLGLO >= YDSL%MYFRSTACTLAT)
    IF (LL_NEEDS_NORTH.OR.LL_NEEDS_SOUTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to get
      IF (LL_NEEDS_NORTH) THEN
        IGLCOMM=IGLGLO+YDSL%NDGLG
      ELSEIF (LL_NEEDS_SOUTH) THEN
        IGLCOMM=IGLGLO-YDSL%NDGLG
      ENDIF
      ITAG=IGLGLO+YDSL%NDGLG
      DO JA = 1, N_REGIONS_NS
        IF (YDGEOMETRY%YRMP%NFRSTLAT(JA) <= IGLCOMM .AND. IGLCOMM <= YDGEOMETRY%YRMP%NLSTLAT(JA)) THEN
          DO JB=1,N_REGIONS_EW
            IPE=NGPSET2PE(JA,JB)
            ISND=ISND+1
            !write(0,*) 'zzz ', MYPROC, ' sends lat ',IGLGLO, 'for lat ',IGLCOMM,' to ',IPE, 'tag ',ITAG
            CALL MPL_SEND(YDSL%NSLONL(JGLLOC), &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
             & KDEST=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
          ENDDO
          EXIT
        ENDIF
      ENDDO
    ELSEIF (LL_HAS_NORTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO-YDSL%NDGLG
      JA=1
      ITAG=IGLCOMM+YDSL%NDGLG
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        IRCV=IRCV+1
        !write(0,*) 'zNz ', MYPROC, ' recvs lat ',IGLCOMM, 'for lat ', IGLGLO,'  from ', IPE, 'tag ',ITAG
        CALL MPL_RECV(ISLONL(IGLCOMM,JB), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
         & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
      ENDDO
    ELSEIF (LL_HAS_SOUTH) THEN
      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO+YDSL%NDGLG
      JA=N_REGIONS_NS
      ITAG=IGLCOMM+YDSL%NDGLG
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        IRCV=IRCV+1
        !write(0,*) 'zSz ', MYPROC, ' recvs lat ',IGLCOMM, 'for lat ', IGLGLO,'  from ', IPE, 'tag ',ITAG
        CALL MPL_RECV(ISLONL(IGLCOMM,JB), &
         & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
         & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
      ENDDO
    ENDIF
  ENDDO
  IF (IRCV > 0) CALL MPL_WAIT(IREQRCV(1:IRCV),CDSTRING='ESLEXTPOL: WAIT FOR RECVS')
  IF (ISND > 0) CALL MPL_WAIT(IREQSND(1:ISND),CDSTRING='ESLEXTPOL: WAIT FOR SENDS')

  ! propagate local latitudes among Bsets
  IRCV=0
  ISND=0
  DO IGLGLO=YDGEOMETRY%YRMP%NFRSTLAT(MY_REGION_NS)-YDSL%NSLWIDEN, &
   &        YDGEOMETRY%YRMP%NLSTLAT(MY_REGION_NS)+YDSL%NSLWIDES
    JGLLOC=IGLGLO-YDSL%NFRSTLOFF
    DO JB=1,N_REGIONS_EW
      IPE=NGPSET2PE(MY_REGION_NS,JB)
      IRCV=IRCV+1
      CALL MPL_RECV(ISLONL(IGLGLO,JB), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
     & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=1,CDSTRING='ESLEXTPOL')
      ISND=ISND+1
      CALL MPL_SEND(YDSL%NSLONL(JGLLOC), &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
       & KDEST=NPRCIDS(IPE),KTAG=1,CDSTRING='ESLEXTPOL')
    ENDDO
  ENDDO
  IF (IRCV > 0) CALL MPL_WAIT(IREQRCV(1:IRCV),CDSTRING='ESLEXTPOL: WAIT FOR RECVS')
  IF (ISND > 0) CALL MPL_WAIT(IREQSND(1:ISND),CDSTRING='ESLEXTPOL: WAIT FOR SENDS')

  ALLOCATE(ISLSTA(-YDSL%NSLWIDEN:YDSL%NDGLG+YDSL%NSLWIDES,N_REGIONS_EW))
  ISLSTA(:,1)=1
  DO JB=2,N_REGIONS_EW
    DO IGLCOMM=-YDSL%NSLWIDEN,YDSL%NDGLG+YDSL%NSLWIDES
      ISLSTA(IGLCOMM,JB)=ISLSTA(IGLCOMM,JB-1)+ISLONL(IGLCOMM,JB-1)
    ENDDO
  ENDDO

  DEALLOCATE(IREQRCV)
  DEALLOCATE(IREQSND)
  ! Second part : communicate latitude rows

  ALLOCATE(IREQRCV((YDSL%NSLWIDES+YDSL%NSLWIDEN)*KFLDSLB*2*N_REGIONS_EW))
  ALLOCATE(IREQSND((YDSL%NSLWIDES+YDSL%NSLWIDEN)*KFLDSLB*2*N_REGIONS_EW))

  IRCV=0
  ISND=0
  DO JGLLOC=ILSB,ILFB

    IGLGLO=JGLLOC+YDSL%NFRSTLOFF

    LL_NEEDS_NORTH=(IGLGLO <= 0)
    LL_NEEDS_SOUTH=(IGLGLO >= YDSL%NDGLG+1)
    LL_HAS_NORTH=(IGLGLO >= YDSL%NDGLG+1-YDSL%NSLWIDES)
    LL_HAS_SOUTH=(IGLGLO <= YDSL%NSLWIDEN)

    IF (LL_NEEDS_NORTH.OR.LL_NEEDS_SOUTH) THEN

      ! Cyclic : IGLCOMM is the global latitude to get
      IF (LL_NEEDS_NORTH) THEN
        IGLCOMM=IGLGLO+YDSL%NDGLG
      ELSEIF (LL_NEEDS_SOUTH) THEN
        IGLCOMM=IGLGLO-YDSL%NDGLG
      ENDIF

      ! determine which NS-task belongs each extra latitude row
      DO JA = 1, N_REGIONS_NS
        IF (YDGEOMETRY%YRMP%NFRSTLAT(JA) <= IGLCOMM .AND. IGLCOMM <= YDGEOMETRY%YRMP%NLSTLAT(JA)) THEN
          DO JB=1,N_REGIONS_EW
            IPE=NGPSET2PE(JA,JB)
            ! receive each extra longitude
            IGPLOC1=ISLSTA(IGLGLO,MY_REGION_EW)
            IGPLOC2=ISLSTA(IGLGLO,MY_REGION_EW)-1+ISLONL(IGLGLO,MY_REGION_EW)
            IGPCOM1=ISLSTA(IGLCOMM,JB)
            IGPCOM2=ISLSTA(IGLCOMM,JB)-1+ISLONL(IGLCOMM,JB)
            ! if my last point is further than the first recv point
            ! if my first point is before the last recv point and
            IF (IGPLOC2 >= IGPCOM1 .AND. IGPCOM2 >= IGPLOC1) THEN 
              IOFFB=MAX(0,IGPCOM1-IGPLOC1)
              ILENB=MIN(IGPLOC2,IGPCOM2)-MAX(IGPLOC1,IGPCOM1)+1
              !write(0,*) 'rek ', MYPROC, ' needs lat ',IGLCOMM, ' for row ', IGLGLO, 'from (',JA,',',JB,') offset=',IOFFB, ' nb=',ILENB, ' total(',myproc,')',YDSL%NSLONL(JGLLOC)
              DO JFLD=1,KFLDSLB
                ITAG=KFLDSLB*IGLTAG(IGLCOMM)+JFLD
                IRCV=IRCV+1
                CALL MPL_RECV(PB1A(YDSL%NSLOFF(JGLLOC)+IOFFB+1:YDSL%NSLOFF(JGLLOC)+IOFFB+ILENB,JFLD,1), &
                 & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRCV), &
                 & KOUNT=ICOUNT,KSOURCE=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDDO

    ELSEIF (LL_HAS_NORTH) THEN

      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO-YDSL%NDGLG
      JA=1
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        ! receive each extra longitude
        IGPLOC1=ISLSTA(IGLGLO,MY_REGION_EW)
        IGPLOC2=ISLSTA(IGLGLO,MY_REGION_EW)-1+ISLONL(IGLGLO,MY_REGION_EW)
        IGPCOM1=ISLSTA(IGLCOMM,JB)
        IGPCOM2=ISLSTA(IGLCOMM,JB)-1+ISLONL(IGLCOMM,JB)
        ! if my last point is further than the first recv point
        ! if my first point is before the last recv point and
        IF (IGPLOC2 >= IGPCOM1 .AND. IGPCOM2 >= IGPLOC1) THEN
          IOFFB=MAX(0,IGPCOM1-IGPLOC1)
          ILENB=MIN(IGPLOC2,IGPCOM2)-MAX(IGPLOC1,IGPCOM1)+1
          !write(0,*) 'rek ', MYPROC, ' sends lat ',IGLGLO, ' for row ', IGLCOMM, ' to (',JA,',',JB,') offset=',IOFFB, ' nb=',ILENB, ' over(',myproc,')',  YDSL%NSLONL(JGLLOC)
          DO JFLD=1,KFLDSLB
            ITAG=KFLDSLB*IGLTAG(IGLGLO)+JFLD
            ISND=ISND+1
            CALL MPL_SEND(PB1A(YDSL%NSLOFF(JGLLOC)+IOFFB+1:YDSL%NSLOFF(JGLLOC)+IOFFB+ILENB,JFLD,1), &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
             & KDEST=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
          ENDDO
        ENDIF
      ENDDO

    ELSEIF (LL_HAS_SOUTH) THEN

      ! Cyclic : IGLCOMM is the global latitude to target
      ! Cyclic : IGLGLO is the global latitude to send
      IGLCOMM=IGLGLO+YDSL%NDGLG
      JA=N_REGIONS_NS
      DO JB=1,N_REGIONS_EW
        IPE=NGPSET2PE(JA,JB)
        ! receive each extra longitude
        IGPLOC1=ISLSTA(IGLGLO,MY_REGION_EW)
        IGPLOC2=ISLSTA(IGLGLO,MY_REGION_EW)-1+ISLONL(IGLGLO,MY_REGION_EW)
        IGPCOM1=ISLSTA(IGLCOMM,JB)
        IGPCOM2=ISLSTA(IGLCOMM,JB)-1+ISLONL(IGLCOMM,JB)
        ! if my last point is further than the first recv point
        ! if my first point is before the last recv point and
        IF (IGPLOC2 >= IGPCOM1 .AND. IGPCOM2 >= IGPLOC1) THEN
          IOFFB=MAX(0,IGPCOM1-IGPLOC1)
          ILENB=MIN(IGPLOC2,IGPCOM2)-MAX(IGPLOC1,IGPCOM1)+1
          !write(0,*) 'rek ', MYPROC, ' sends lat ',IGLGLO, ' for row ', IGLCOMM, ' to (',JA,',',JB,') offset=',IOFFB, ' nb=',ILENB, ' over(',myproc,')', YDSL%NSLONL(JGLLOC)
          DO JFLD=1,KFLDSLB
            ITAG=KFLDSLB*IGLTAG(IGLGLO)+JFLD
            ISND=ISND+1
            CALL MPL_SEND(PB1A(YDSL%NSLOFF(JGLLOC)+IOFFB+1:YDSL%NSLOFF(JGLLOC)+IOFFB+ILENB,JFLD,1), &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(ISND), &
             & KDEST=NPRCIDS(IPE),KTAG=ITAG,CDSTRING='ESLEXTPOL')
          ENDDO
        ENDIF
      ENDDO

    ENDIF

  ENDDO

  IF (IRCV > 0) CALL MPL_WAIT(IREQRCV(1:IRCV),CDSTRING='ESLEXTPOL: WAIT FOR RECVS')
  IF (ISND > 0) CALL MPL_WAIT(IREQSND(1:ISND),CDSTRING='ESLEXTPOL: WAIT FOR SENDS')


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

IF (LSLDEBUG) THEN
  CALL ABOR1(' ESLEXTPOL: call to CHECK_SL_STRUCT not ready for plane geometry')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',1,ZHOOK_HANDLE)
END SUBROUTINE ESLEXTPOL
