SUBROUTINE SLCSET(YDSL,KASET,KBSET,&
 & KDGLG,KDLON,KDGSAG,KDGENG,KDGUXL,KDGUXG,KDGSAL,KDGENL,&
 & KDSUR1,KDLSUR,KDGSUR,KGPTOT,&
 & KPTRFLOFF,KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
 & KSTA,KONL,KLOENG,KPTRFRSTLAT,KFRSTLAT,KLSTLAT,&
 & PMU,PSQM2,LDCSETONLY)

!**** *SLCSET * - Routine to initialize parallel environment
!                 necessary for horizontal interpolations. 
!                 Works with a lateral band of NSLWIDE latitudes in the halo. 

!                 Called only if DM code.
!                 For distributed memory computations are DM-local.

!     Purpose.
!     --------
!     initialise communication tables and test for horizontal 
!     interpolations.

!     Additional remarks for ALADIN:
!     - For the semi-Lagrangian or the observations interpolations the
!       calculations concern the sub-domain C+I; the consequence is that
!       KGPTOT_CAP and KDGUXG are used instead of KGPTOT and KDGENG 
!       (KGPTOT_CAP < or = KGPTOT; KDGUXG < or = KDGENG).
!       GM: code was commented out so reverted to KDGENG and KGPTOT
!     - For FULL-POS interpolations the 
!       calculations concern the whole domain C+I+E
!     - This program assumes that in ALADIN: KDGSAG=KDGSAL=1, KDGENG=KDGLG,
!       KLOENG(jgl)=KDLON for all latitudes, so simplications using
!       hard coded KDLON are not made in order to make the code as common
!       as possible between ARPEGE and ALADIN.

!**   Interface.
!     ----------
!        *CALL* *SLCSET *

!        Explicit arguments :
!        --------------------
!         INPUT:
!          YDSL        - SL_STRUCT definition
!          KASET       - north-south set (1..N_REGIONS_NS)
!          KBSET       - west-east set (1..N_REGIONS(KASET))
!          KDGLG       - number of latitude rows
!          KDLON       - length of a row of latitude near equator
!          KDGSAG      - Global version of KDGSA
!          KDGENG      - Global version of KDGEN
!          KDGUXL      - local last row in C+I zone in distributed memory Aladin
!          KDGUXG      - Global version of NDGUX (to be removed !)
!          KDGSAL      - Local version of KDGSA , always 1
!          KDGENL      - No. of latitude rows for which this process has grid points
!          KDSUR1      - over dimensioning of KDLON for technical reasons
!          KDLSUR      - KDLON+KDSUR1
!          KDGSUR      - number of additional rows at each pole for semi-lagrangian
!                        job or calculation of observation equivalents
!          KGPTOT      - Total number of grid columns on a PE
!          KSTA        - Position of first grid column for the latitudes on
!                        a processor
!          KONL        - number of grid columns for the latitudes on a processor
!          KLOENG      - Number of grid points per latitude
!          KPTRFRSTLAT - pointer to the first latitude of each a-set in
!                        KSTA and KONL arrays
!          KFRSTLAT    - first lat of each a-set in grid-point space
!          KLSTLAT     - last lat of each a-set in grid-point space
!          KPTRFLOFF   - offset for pointer to the first latitude of own a-set
!                        KSTA and KONL arrays
!          KFRSTLOFF   - offset for first lat of own a-set in grid-point space,
!                        i.e. kfrstloff=kfrstlat(KASET)-1
!          KYFRSTACTLAT- first actual lat on this PE in grid-point space,
!                        it is kfrstlat(KASET)
!          KYLSTACTLAT - last actual lat on this PE in grid-point space,
!                        it is klstlat(KASET)
!          PMU         - mu              sin(theta)
!          PSQM2       - SQRT(R1MU2)     cos(theta)
!          LDCSETONLY  - optional, if true exit before calling slrset, default false
!                        used in mkglobstab, where some minimal halo info is required

!         OUTPUT:
!          YDSL         - SL_STRUCT definition

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls SLRSET if NPROC > 1.
!      Is called by SUSC2.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!      MPP Group *ECMWF*
!      Original : 95-10-01

!     Modifications.
!     --------------
!      G. Mozdzynski (Dec 2001): support radiation grid
!      A. Bogatchev (April 2002): fixed bug for IALFGLO in LELAM case
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F. Vana  (August 2007): optimized size of SL buffer for NEC SX
!      Y. Seity (May 2009): bf for B-level parrallelisation for LAMs (ZDIST)
!      R. El Khatib 02-Jul-2009 Bugfix for Aladin
!      K. Yessad (Jun 2009): unified version of SLRSET.
!      G. Mozdzynski (Dec 2010): optimisation to reduce halo volume
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LOUTPUT  ,LMPDIAG  ,LALLOPR  ,&
 & LELAM    ,LSLAG   ,NCONF    ,N_REGIONS_NS    ,N_REGIONS_EW
USE YOMMP    , ONLY : NSLPAD
USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT,         NULERR  
USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMSLREP , ONLY : NADMAP   ,RSASIGN
USE EINT_MOD , ONLY : SL_STRUCT
USE MPL_MODULE

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KASET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPTOT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUXL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUXG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDSUR1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPTRFLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYFRSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYLSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA(KDGSAG:KDGENG+N_REGIONS_NS-1,N_REGIONS_EW) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KONL(KDGSAG:KDGENG+N_REGIONS_NS-1,N_REGIONS_EW) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOENG(KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPTRFRSTLAT(N_REGIONS_NS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLAT(N_REGIONS_NS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLSTLAT(N_REGIONS_NS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU(KDGSAG:KDGENG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSQM2(KDGSAG:KDGENG) 
LOGICAL,INTENT(IN),OPTIONAL      :: LDCSETONLY

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLSA(1:KDGENL)
REAL(KIND=JPRB) :: ZLFA(1:KDGENL)

INTEGER(KIND=JPIM) :: IALF, IALFGLO, IALS, IALSGLO, &
 & IDLSUREAST, IDLSURWEST, INSWIDE, IFF, IGLGLO, &
 & IGLLOC, IGPREM, ILF, ILON, ILS, IPERIOD, &
 & IPTF, IPTS, IPTSET, IROFINC, ISLPAD, &
 & ISS, IU, JGLGLO, JGLGLO2, JGLLOC, JGLLOC2, &
 & JLON, JROC, JROF, JLP, IPT, ILPT, IST, IEND, &
 & JFLD, IGLSLOC, IGLSGLO, ISLWM2W, ISLWM2E, IMAPLEN

INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP(:,:)

LOGICAL :: LLCOND, LLP, LLNOR, LLSUD, LLHALO, LLCSETONLY

REAL(KIND=JPRB) :: Z1GP, Z1GPMAX, ZANGLEW,  ZANGLEE, ZDEN, ZDISTW, ZDISTE,&
 & ZDLW, ZDLE, ZDLMAXW, ZDLMAXE, ZDLSW, ZDLSE, ZGPTSW, ZGPTSE, &
 & ZMAXA, ZMINA, ZNUMW, ZNUME, ZRAPW, ZRAPE, ZISLWM2W, ZISLWM2E
REAL(KIND=JPRB) :: ZDLON, ZLAT, ZA, ZC, ZDISTKMW, ZDISTKME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "slrset.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLCSET',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLCSETONLY=.FALSE.
IF( PRESENT(LDCSETONLY) ) LLCSETONLY=LDCSETONLY

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

!*       1. COMPUTATION OF NSLSTA,NSLONL,NSLOFF.
!        ---------------------------------------
IF( YDSL%CVER=='SL' .OR. YDSL%CVER=='AD' .OR. YDSL%CVER=='FP' .OR. &
  & YDSL%CVER=='OB' .OR. YDSL%CVER=='OA' )THEN
  YDSL%NSLGROUP=1
  YDSL%NSLWIDEN=YDSL%NSLWIDE
  YDSL%NSLWIDES=YDSL%NSLWIDE
  YDSL%NSLWIDEW=YDSL%NSLWIDE
  YDSL%NSLWIDEE=YDSL%NSLWIDE
ELSEIF( YDSL%CVER=='RI' .OR. YDSL%CVER=='RO' .OR. YDSL%CVER=='PI' .OR. YDSL%CVER=='PO')THEN
  YDSL%NSLGROUP=2
  YDSL%NSLWIDE=MAX(YDSL%NSLWIDEN,YDSL%NSLWIDES,YDSL%NSLWIDEW,YDSL%NSLWIDEN)
ELSE
  CALL ABOR1(' SLCSET: YDSL%CVER UNKNOWN')
ENDIF

!WRITE(NULOUT,'("SLCSET CALLED YDSL%CVER=",A2)')YDSL%CVER

IF(ASSOCIATED(YDSL%NSLSTA)) DEALLOCATE(YDSL%NSLSTA)
ALLOCATE(YDSL%NSLSTA(KDGSAL-YDSL%NSLWIDEN:KDGENL+YDSL%NSLWIDES))
IF (LLP) WRITE(IU,9) 'YDSL%NSLSTA ',SIZE(YDSL%NSLSTA),SHAPE(YDSL%NSLSTA)

IF(ASSOCIATED(YDSL%NSLONL)) DEALLOCATE(YDSL%NSLONL)
ALLOCATE(YDSL%NSLONL(KDGSAL-YDSL%NSLWIDEN:KDGENL+YDSL%NSLWIDES))
IF (LLP) WRITE(IU,9) 'YDSL%NSLONL ',SIZE(YDSL%NSLONL),SHAPE(YDSL%NSLONL)

IF(ASSOCIATED(YDSL%NSLOFF)) DEALLOCATE(YDSL%NSLOFF)
ALLOCATE(YDSL%NSLOFF(KDGSAL-YDSL%NSLWIDEN:KDGENL+YDSL%NSLWIDES))
IF (LLP) WRITE(IU,9) 'YDSL%NSLOFF ',SIZE(YDSL%NSLOFF),SHAPE(YDSL%NSLOFF)

IF( YDSL%CVER=='SL' .OR. YDSL%CVER=='AD' )THEN
  ALLOCATE(IMAP(4,KDGLG))
  IMAPLEN=0
ENDIF

IF( YDSL%NSLPAD == 0 .AND. NSLPAD /= 0 )THEN
! only set YDSL%NSLPAD if it is not already set, useful for debugging halos
  YDSL%NSLPAD=NSLPAD
ENDIF

!     IDLSURWEST: number of extra points at start of complete latitude.
!     IDLSUREAST: number of extra points at end of complete latitude.
!     INSWIDE   : maximum north/south stencil width
!     IPERIOD   : extra points at start/end of complete latitude to ensure
!                 interpolation can be performed correctly
IDLSURWEST=1
IDLSUREAST=2
INSWIDE = 2
IF (KDLON == 1) THEN
  IPERIOD=KDSUR1
ELSE
  IPERIOD=IDLSURWEST+IDLSUREAST
ENDIF
IF (IPERIOD /= (KDLSUR-KDLON)) THEN
  WRITE(NULERR,*) ' SLCSET, KDLON=',KDLON,' KDLSUR=',KDLSUR
  CALL ABOR1(' SLCSET: IPERIOD AND KDLSUR ARE NOT CONSISTENT')
ENDIF

DO JGLLOC=KDGSAL-YDSL%NSLWIDEN,KDGENL+YDSL%NSLWIDES
  YDSL%NSLSTA(JGLLOC)=-999999999
  YDSL%NSLONL(JGLLOC)=-999999999
  YDSL%NSLOFF(JGLLOC)=-999999999
ENDDO

DO JGLGLO=KFRSTLAT(KASET),KLSTLAT(KASET)
  IF( YDSL%NSLGROUP==1 )THEN
    IGLLOC=MAX(-YDSL%NSLWIDE,JGLGLO-KFRSTLOFF)
  ELSE
    IGLLOC=JGLGLO-KFRSTLOFF
  ENDIF
  IF (KONL(KPTRFLOFF+IGLLOC,KBSET) > 0) THEN
    ISS=KSTA(KPTRFLOFF+IGLLOC,KBSET)
    IFF=ISS+KONL(KPTRFLOFF+IGLLOC,KBSET)-1
    ZLSA(IGLLOC)=REAL(ISS-1,JPRB)/REAL(KLOENG(JGLGLO),JPRB)
    ZLFA(IGLLOC)=REAL(IFF-1,JPRB)/REAL(KLOENG(JGLGLO),JPRB)
  ENDIF
ENDDO

IPTSET=0

ISLWM2W=YDSL%NSLWIDEW-KDGSUR+1
ISLWM2E=YDSL%NSLWIDEE-KDGSUR+1
ZISLWM2W=REAL(ISLWM2W,JPRB)
ZISLWM2E=REAL(ISLWM2E,JPRB)

!OCL  NOPREEX
IF (LELAM) THEN
  IF( YDSL%NSLGROUP==1 )THEN
    ZDISTW=ZISLWM2W/REAL(KDLON,JPRB)
    ZDISTE=ZISLWM2E/REAL(KDLON,JPRB)
  ELSE
    ZDISTW=(MIN(EDELX,EDELY)*ZISLWM2W)/RA
    ZDISTE=(MIN(EDELX,EDELY)*ZISLWM2E)/RA
  ENDIF
ELSE
  ZDISTW=(RPI*ZISLWM2W)/(REAL(KDGLG,JPRB)+0.5_JPRB)
  ZDISTE=(RPI*ZISLWM2E)/(REAL(KDGLG,JPRB)+0.5_JPRB)
ENDIF

ILS = MAX(KDGSAG,KYFRSTACTLAT-YDSL%NSLWIDEN)-KFRSTLOFF
ILF = MIN(KDGENG,KYLSTACTLAT +YDSL%NSLWIDES)-KFRSTLOFF

!     Loop over my processors lats, -/+ NSLWIDE, but bound by KDGSAG,KDGENG.

DO JGLLOC=ILS,ILF

  IF (LELAM) THEN
    IGLGLO=1
  ELSE
    IGLGLO=JGLLOC+KFRSTLOFF
  ENDIF

  IF( YDSL%NSLGROUP==1 )THEN
    IALS=MAX(KYFRSTACTLAT,JGLLOC+KFRSTLOFF-YDSL%NSLWIDEN)-KFRSTLOFF
    IALF=MIN(KYLSTACTLAT ,JGLLOC+KFRSTLOFF+YDSL%NSLWIDES)-KFRSTLOFF
  ELSE
    IALS=MAX(KYFRSTACTLAT,JGLLOC+KFRSTLOFF-MAX(YDSL%NSLWIDEN,YDSL%NSLWIDES))-KFRSTLOFF
    IALF=MIN(KYLSTACTLAT ,JGLLOC+KFRSTLOFF+MAX(YDSL%NSLWIDEN,YDSL%NSLWIDES))-KFRSTLOFF
  ENDIF
  IF( IALS < 1.OR. IALS > KDGENL )THEN
    CALL ABOR1(' SLCSET: INVALID STARTING LOCAL LATITUDE IALS')
  ENDIF
  IF( IALF < 1.OR. IALF > KDGENL )THEN
    CALL ABOR1(' SLCSET: INVALID ENDING LOCAL LATITUDE IALF')
  ENDIF

  ZMINA=1.0_JPRB
  ZMAXA=0.0_JPRB

!       For DM-local latitude JGLLOC, loop -/+ YDSL%NSLWIDE latitudes to find 
!       max and min angles for my core region.

  LLHALO=.FALSE.
  DO JGLLOC2=IALS,IALF
    IF (KONL(KPTRFLOFF+JGLLOC2,KBSET) > 0) THEN
      ZMINA=MIN(ZMINA,ZLSA(JGLLOC2))
      ZMAXA=MAX(ZMAXA,ZLFA(JGLLOC2))
      LLHALO=.TRUE.
    ENDIF
  ENDDO

!       For DM-local latitude JGLLOC, loop -/+ YDSL%NSLWIDE latitudes to find 
!       max angular separation due to overdimension of KDGSUR relative to
!       the number of northern latitudes actually necessary to do 
!       interpolations, and max angular separation for one grid point 
!       (for interpolation grid requirements).

  IF( LLHALO )THEN

    IF (LELAM) THEN

      Z1GPMAX=1.0_JPRB/REAL(KDLON,JPRB)
      ZDLMAXW=ZDISTW
      ZDLMAXE=ZDISTE

    ELSE

      IALSGLO = MAX(KDGSAG,JGLLOC+KFRSTLOFF-INSWIDE)
      IALFGLO = MIN(KDGENG,JGLLOC+KFRSTLOFF+INSWIDE)

      Z1GPMAX=0.0_JPRB
      ZDLMAXW=0.0_JPRB
      ZDLMAXE=0.0_JPRB

      DO JGLGLO2=IALSGLO,IALFGLO
        Z1GP=1.0_JPRB/REAL(KLOENG(JGLGLO2),JPRB)
        Z1GPMAX=MAX(Z1GPMAX,Z1GP)
        ZNUMW=COS(ZDISTW)-(PMU(JGLGLO2)*PMU(JGLGLO2))
        ZNUME=COS(ZDISTE)-(PMU(JGLGLO2)*PMU(JGLGLO2))
        ZDEN=PSQM2(JGLGLO2)*PSQM2(JGLGLO2)
        ZRAPW=MIN(1.0_JPRB,MAX(0.0_JPRB, ZNUMW/ZDEN ))
        ZRAPE=MIN(1.0_JPRB,MAX(0.0_JPRB, ZNUME/ZDEN ))
        ZDLW=ACOS(ZRAPW)/(2.0_JPRB*RPI)
        ZDLE=ACOS(ZRAPE)/(2.0_JPRB*RPI)
        ZDLMAXW=MAX(ZDLMAXW,ZDLW)
        ZDLMAXE=MAX(ZDLMAXE,ZDLE)
      ENDDO

    ENDIF

!       Add 1 grid point for west and east interpolation grid.

    ZANGLEW=ZDLMAXW+Z1GPMAX
    ZANGLEE=ZDLMAXE+Z1GPMAX
    ZGPTSW=ZANGLEW*REAL(KLOENG(IGLGLO),JPRB)+0.5_JPRB
    ZGPTSE=ZANGLEE*REAL(KLOENG(IGLGLO),JPRB)+0.5_JPRB
    ZANGLEW=ZGPTSW/REAL(KLOENG(IGLGLO),JPRB)
    ZANGLEE=ZGPTSE/REAL(KLOENG(IGLGLO),JPRB)

    ZMINA=ZMINA-ZANGLEW
    ZMAXA=ZMAXA+ZANGLEE

!       Find latitude fraction and correct to ensure enough points present 
!       for interpolation requirements.

!       note IPTS will be set to the nearest westerly grid point
!       also IPTF will be set to the nearest easterly grid point.

    ZDLSW=REAL(IDLSURWEST,JPRB)
    ZDLSE=REAL(IDLSUREAST,JPRB)
    IPTS=FLOOR  (ZMINA*REAL(KLOENG(IGLGLO))-ZDLSW)
    IPTF=CEILING(ZMAXA*REAL(KLOENG(IGLGLO))+ZDLSE)

!       Rotate to other side if mimic lats (for ARPEGE only).

    IF( (.NOT.LELAM) .AND. (IGLGLO < 1.OR. IGLGLO > KDGLG) )THEN
      IF( IPTS > KLOENG(IGLGLO)/2 )THEN
        IPTS=IPTS-KLOENG(IGLGLO)/2
        IPTF=IPTF-KLOENG(IGLGLO)/2
      ELSE
        IPTS=IPTS+KLOENG(IGLGLO)/2
        IPTF=IPTF+KLOENG(IGLGLO)/2
      ENDIF
    ENDIF

!       Set NSLSTA and NSLONL to cover halo plus core area, but never more than
!       a whole latitude. Also force whole latitudes for polar latitudes. If
!       halo covers whole latitude then modify ZANGLE and ZGPTS to indicate
!       this on output.

    ISLPAD=YDSL%NSLPAD

!       Leave ISLPAD space either side of start and end points, which
!       will be left initialised to a huge number to trap halo problems
!       should they occur in the future.

    IF (LELAM) THEN
      LLCOND=IPTF-IPTS+1 >= KLOENG(IGLGLO)
    ELSE
      LLCOND=IPTF-IPTS+1 >= KLOENG(IGLGLO) .OR.&
       & (IGLGLO <= 1+(YDSL%NSLWIDEN-1).OR.&
       & IGLGLO >= KDGLG-(YDSL%NSLWIDES-1))  
    ENDIF
  
    IF (LLCOND) THEN
      YDSL%NSLSTA(JGLLOC)=1
      YDSL%NSLONL(JGLLOC)=KLOENG(IGLGLO)
      YDSL%NSLOFF(JGLLOC)=IPTSET+ISLPAD+1
      IPTSET=IPTSET+KLOENG(IGLGLO)+IPERIOD+ISLPAD*2
      ZANGLEW=1.0_JPRB
      ZANGLEE=1.0_JPRB
      ZGPTSW=KLOENG(IGLGLO)
      ZGPTSE=KLOENG(IGLGLO)
    ELSE
      YDSL%NSLSTA(JGLLOC)=IPTS
      YDSL%NSLONL(JGLLOC)=IPTF-IPTS+1
      YDSL%NSLOFF(JGLLOC)=IPTSET+ISLPAD
      IPTSET=IPTSET+YDSL%NSLONL(JGLLOC)+ISLPAD*2
    ENDIF

  ELSE

    YDSL%NSLSTA(JGLLOC)=0
    YDSL%NSLONL(JGLLOC)=0
    YDSL%NSLOFF(JGLLOC)=0
    ZDLMAXW=0.0_JPRB
    ZDLMAXE=0.0_JPRB
    Z1GPMAX=0.0_JPRB
    ZANGLEW=0.0_JPRB
    ZANGLEE=0.0_JPRB
    ZGPTSW=0.0_JPRB
    ZGPTSE=0.0_JPRB

  ENDIF

  IF( YDSL%CVER=='SL' .OR. YDSL%CVER=='AD' )THEN
    IF( IGLGLO>=1.AND.IGLGLO<=KDGLG )THEN
      IMAPLEN=IMAPLEN+1
      IF( IMAPLEN > KDGLG ) CALL ABOR1('SLCSET: IMAPLEN > KDGLG')
      IMAP(1,IMAPLEN)=IGLGLO
      IMAP(2,IMAPLEN)=YDSL%NSLSTA(JGLLOC)
      IMAP(3,IMAPLEN)=YDSL%NSLONL(JGLLOC)
      IMAP(4,IMAPLEN)=YDSL%NSLOFF(JGLLOC)
    ENDIF
  ENDIF
  
!       optional diagnostic output

  IF( LOUTPUT.AND.LMPDIAG )THEN

!       Calculate the distance in KM from ZGPTS and this latitude.
!       The following are only for diagnostic purposes.

    Z1GP=1.0_JPRB/REAL(KLOENG(IGLGLO),JPRB)
    ZDLON=Z1GP*2.0_JPRB*RPI
    ZLAT=ASIN(PMU(IGLGLO))
    ZA=COS(ZLAT)*SIN(ZDLON/2.0_JPRB)
    ZC=2.0_JPRB * ASIN( MIN(1.0_JPRB,ZA) )
    ZDISTKMW=ZGPTSW * RA * ZC /1000.0_JPRB
    ZDISTKME=ZGPTSE * RA * ZC /1000.0_JPRB

    WRITE(NULOUT,'(" SLCSET INFO: GLOBAL LAT=",I3,&
     & " N",A2,"STA=",I5,&
     & " N",A2,"ONL=",I5,&
     & " N",A2,"OFF=",I8,&
     & " ZDLMAXW=",F10.5," ZDLMAXE=",F10.5,&
     & " Z1GPMAX=",F10.5,&
     & " ZANGLEW=",F10.5," ZANGLEE=",F10.5,&
     & " ZGPTSW=",F10.5," ZGPTSE=",F10.5,&
     & " ZDISTKMW=",F10.1," ZDISTKME=",F10.1)')&
     & IGLGLO,&
     & YDSL%CVER,YDSL%NSLSTA(JGLLOC),YDSL%CVER,YDSL%NSLONL(JGLLOC),YDSL%CVER,YDSL%NSLOFF(JGLLOC),&
     & ZDLMAXW,ZDLMAXE,Z1GPMAX,ZANGLEW,ZANGLEE,ZGPTSW,ZGPTSE,ZDISTKMW,ZDISTKME
  ENDIF

ENDDO

IF( YDSL%CVER=='SL' .OR. YDSL%CVER=='AD' )THEN
  IF(ASSOCIATED(YDSL%NSLMAP)) DEALLOCATE(YDSL%NSLMAP)
  ALLOCATE(YDSL%NSLMAP(4,IMAPLEN))
  YDSL%NSLMAP(:,1:IMAPLEN)=IMAP(:,1:IMAPLEN)
  DEALLOCATE(IMAP)
ENDIF

!     ------------------------------------------------------------------

!*       2. COMPUTATION OF NSLCORE:
!           (position of core points in interpolation buffer).
!        -----------------------------------------------------

IF(ASSOCIATED(YDSL%NSLCORE)) DEALLOCATE(YDSL%NSLCORE)
ALLOCATE(YDSL%NSLCORE(KGPTOT))
IF(LLP)WRITE(IU,9) 'YDSL%NSLCORE  ',SIZE(YDSL%NSLCORE  ),SHAPE(YDSL%NSLCORE)

IROFINC=0
IGLLOC=1
IGPREM=KONL(KPTRFLOFF+IGLLOC,KBSET)

DO JROF=1,KGPTOT
  IF (IGPREM == 0) THEN
    IGLLOC=IGLLOC+1
    IGPREM=KONL(KPTRFLOFF+IGLLOC,KBSET)
    DO WHILE (IGPREM <= 0)
      IGLLOC=IGLLOC+1
      IGPREM=KONL(KPTRFLOFF+IGLLOC,KBSET)
    ENDDO
    IROFINC=IROFINC+IPERIOD
  ENDIF
  IGPREM=IGPREM-1
  IROFINC=YDSL%NSLOFF(IGLLOC)+&
   & KONL(KPTRFLOFF+IGLLOC,KBSET)-IGPREM-1+&
   & KSTA(KPTRFLOFF+IGLLOC,KBSET)-YDSL%NSLSTA(IGLLOC)-JROF  
  YDSL%NSLCORE(JROF)=IROFINC+1+JROF
ENDDO

!     ------------------------------------------------------------------

!*       3. COMPUTATION OF NSLEXT:
!           (data structure used by routines LASCAW, FPSCAW).
!        ----------------------------------------------------

IF(ASSOCIATED(YDSL%NSLEXT)) DEALLOCATE(YDSL%NSLEXT)
ALLOCATE(YDSL%NSLEXT(1-KDLON:KDLON+KDLON,1-YDSL%NSLWIDEN:KDGENL+YDSL%NSLWIDES))
IF(LLP)WRITE(IU,9) 'YDSL%NSLEXT   ',SIZE(YDSL%NSLEXT   ),SHAPE(YDSL%NSLEXT )

DO JGLLOC= 1-YDSL%NSLWIDEN,KDGENL+YDSL%NSLWIDES
  DO JLON=1-KDLON,KDLON+KDLON
    YDSL%NSLEXT(JLON,JGLLOC)=-999999999
  ENDDO
ENDDO

DO JGLGLO=MAX(KDGSAG,KFRSTLAT(KASET)-YDSL%NSLWIDEN)&
   & ,MIN(KDGENG,KLSTLAT(KASET)+YDSL%NSLWIDES)  
  IGLLOC=JGLGLO-KFRSTLAT(KASET)+1
  DO JLON=1-KDLON,KDLON+KDLON
    ILON=JLON
    IF( (.NOT.LELAM).AND.(JGLGLO < 1.OR. JGLGLO > KDGLG) )THEN
      ILON=ILON+KLOENG(JGLGLO)/2
    ENDIF
    ILON=MOD(ILON-YDSL%NSLSTA(IGLLOC)+KLOENG(JGLGLO),KLOENG(JGLGLO))+1
    IF (YDSL%NSLSTA(IGLLOC) == 1.AND.&
       & YDSL%NSLONL(IGLLOC) == KLOENG(JGLGLO).AND.&
       & ILON == KLOENG(JGLGLO)) THEN  
      ILON=0
    ENDIF
    YDSL%NSLEXT(JLON,IGLLOC)=ILON
!   IF (LOUTPUT.AND.LMPDIAG) THEN
!     WRITE(NULOUT,'(&
!      &" SLCSET: JLON,JGLGLO,IGLLOC,N",A2,"EXT(JLON,IGLLOC)=",&
!      &4(2X,I6))') YDSL%CVER,JLON,JGLGLO,IGLLOC,YDSL%NSLEXT(JLON,IGLLOC)
!   ENDIF
  ENDDO
ENDDO
IF (LOUTPUT.AND.LMPDIAG) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       4. COMPUTATION OF NASLB1:
!           THEN CALL SLRSET IF NPROC > 1.
!        ---------------------------------------------

YDSL%NASLB1_TRUE=IPTSET
!     Modify NASLB1 to avoid bad values for bank conflicts
!     choice of '27' is empirical(good for both vpp700 and vpp5000).
!     Similar tests repeated for NEC SX platform peaks for (1024,29).
!     Logically the original (512,27) is replaced by the new couple.
IF(MOD(YDSL%NASLB1_TRUE,1024) == 0) THEN
  YDSL%NASLB1=YDSL%NASLB1_TRUE+29
ELSE
  YDSL%NASLB1=((YDSL%NASLB1_TRUE-1)/1024 +1 ) * 1024 +29
ENDIF

! EXIT IF ONLY BASIC SLCSET HALO DATA STRUCTURES ARE REQUIRED
! i.e. when we don't need to do slcomm* communication with this SL_STRUCT object

IF( LLCSETONLY )THEN
  IF (LHOOK) CALL DR_HOOK('SLCSET',1,ZHOOK_HANDLE)
  RETURN
ENDIF

WRITE(NULOUT,'(" YDSL%CVER=",A2," YDSL%NASLB1=",I7," YDSL%NASLB1_TRUE=",I7)') YDSL%CVER,&
  & YDSL%NASLB1,YDSL%NASLB1_TRUE

!     Allocate NADMAP and RSASIGN (required for SL adjoint)

!     NADMAP is initialised to values so that SL buffer points are unique

!     RSASIGN is initialised to handle symmetric and antisymmetric
!     properties of fields at polar latitudes
!       RSASIGN(:,1)= 1.0  (for fields where RPARSL1 = 1.0)
!       RSASIGN(:,2)= 1.0  (for non mirror latitudes)
!                   =-1.0  (for mirror latitudes)

IF ( YDSL%CVER == 'AD'.AND.LSLAG.AND.(NCONF == 131.OR.NCONF == 401.OR.NCONF == 801.OR.NCONF==601 ) ) THEN
  ALLOCATE(NADMAP(YDSL%NASLB1*(NFLEVG+2)))
  IF (LLP) WRITE(NULOUT,9) 'NADMAP ',SIZE(NADMAP),SHAPE(NADMAP)
  ALLOCATE(RSASIGN(YDSL%NASLB1,2))
  IF (LLP) WRITE(NULOUT,9) 'RSASIGN',SIZE(RSASIGN),SHAPE(RSASIGN)
  DO JROF=1,YDSL%NASLB1*(NFLEVG+2)
    NADMAP(JROF)=JROF
  ENDDO
  DO JFLD=1,YDSL%NASLB1
    RSASIGN(JFLD,1)=1.0_JPRB
    RSASIGN(JFLD,2)=1.0_JPRB
  ENDDO
!     ** Search through all latitudes within halo region.
  DO JGLLOC=ILS,ILF
    IGLGLO=JGLLOC+KFRSTLOFF
    LLNOR=(IGLGLO >= KDGSAG).AND.(IGLGLO <= 0)
    LLSUD=(IGLGLO >= KDGLG+1).AND.(IGLGLO <= KDGENG)
    IF (LLNOR.OR.LLSUD) THEN
      IF (LLNOR) IGLSGLO=1-IGLGLO
      IF (LLSUD) IGLSGLO=2*KDGLG+1-IGLGLO
!         * Local view 
      IGLLOC=IGLGLO-KFRSTLOFF
      IGLSLOC=IGLSGLO-KFRSTLOFF
!         * Determine which mirror points come from this processors core region.
      DO JLP=YDSL%NSLSTA(IGLLOC),YDSL%NSLONL(IGLLOC)+YDSL%NSLSTA(IGLLOC)-1
        ILPT=MOD(JLP-1+KLOENG(IGLGLO),KLOENG(IGLGLO))+1
        IPT =YDSL%NSLOFF(IGLLOC)+&
         & MOD(ILPT-YDSL%NSLSTA(IGLLOC)+KLOENG(IGLGLO),KLOENG(IGLGLO))  
        IPTF=YDSL%NSLOFF(IGLSLOC)+&
         & MOD(ILPT-YDSL%NSLSTA(IGLSLOC)+KLOENG(IGLSGLO),KLOENG(IGLSGLO))  
!           Mark which mirrored latitudes points close to the poles require 
!           correction for symmetric and antisymmetric properties
        RSASIGN(IPT+1,2)=-1.0_JPRB
!           Remap mirror points that are located on this processor
        IF ( (YDSL%NSLOFF(IGLSLOC) <= IPTF).AND.&
           & (IPTF <= YDSL%NSLOFF(IGLSLOC)+YDSL%NSLONL(IGLSLOC)-1) ) THEN  
          DO JFLD=1,NFLEVG+2
            NADMAP((JFLD-1)*YDSL%NASLB1+IPT+1)=(JFLD-1)*YDSL%NASLB1+IPTF+1
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  DO JGLLOC=ILS,ILF
    IF (KLOENG(JGLLOC+KFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+KLOENG(JGLLOC+KFRSTLOFF)
!         Remap 3 point latitudinal extensions
      DO JFLD=1,NFLEVG+2
        NADMAP((JFLD-1)*YDSL%NASLB1+IEND+2)=NADMAP((JFLD-1)*YDSL%NASLB1+IST+3)
        NADMAP((JFLD-1)*YDSL%NASLB1+IEND+1)=NADMAP((JFLD-1)*YDSL%NASLB1+IST+2)
        NADMAP((JFLD-1)*YDSL%NASLB1+IST +1)=NADMAP((JFLD-1)*YDSL%NASLB1+IEND )
      ENDDO
    ENDIF
  ENDDO
  DO JGLLOC=ILS,ILF
    IF (KLOENG(JGLLOC+KFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+KLOENG(JGLLOC+KFRSTLOFF)
!         Make 3 point latitudinal extensions consistent
      RSASIGN(IEND+2,2)=RSASIGN(IST+3,2)
      RSASIGN(IEND+1,2)=RSASIGN(IST+2,2)
      RSASIGN(IST +1,2)=RSASIGN(IEND ,2)
    ENDIF
  ENDDO
! DO JROF=1,YDSL%NASLB1
!   WRITE(NULOUT,'("SLCSET: SLBUF POINT ",I10," IS REMAPPED TO ",I10)')&
!    &JROF,NADMAP(JROF)
! ENDDO
! DO JROF=1,YDSL%NASLB1
!   WRITE(NULOUT,'("SLCSET: RSASIGN(n,2) POINT ",I10," HAS SIGN ",E10.3)')&
!    &JROF,RSASIGN(JROF,2)
! ENDDO
ENDIF

IF (YDSL%NSLWIDE > 0) THEN

  IF (NPROC > 1) THEN
    CALL SLRSET(YDSL,&
     & KDGLG,KDLON,KDGSAG,KDGENG,KDGUXL,KDGUXG,KDGSAL,KDGENL,&
     & KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
     & KSTA,KONL,KLOENG,KPTRFRSTLAT,KFRSTLAT,KLSTLAT)
!         Check that NASLB1 is big enough to contain communication data
    DO JROC=1,YDSL%NSLPROCS
      IF(YDSL%NSLSENDPTR(JROC+1)-YDSL%NSLSENDPTR(JROC) > YDSL%NASLB1) THEN
        WRITE(NULOUT,*) ' SLCSET: YDSL%NASLB1 too small',&
         & YDSL%NSLSENDPTR(JROC+1)-YDSL%NSLSENDPTR(JROC),&
         & ' required, but the value is ',YDSL%NASLB1  
        CALL ABOR1('SLCSET: NASLB1 too small')
      ENDIF
    ENDDO
  ELSE
!         NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM are not needed
!         and are therefore zeroed
    YDSL%NSLPROCS=0
    YDSL%NSLRPT=0
    YDSL%NSLSPT=0
    IF (LOUTPUT) THEN
      WRITE(IU,'(" SLCSET: N",A2,"PROCS=",I6)') YDSL%CVER,YDSL%NSLPROCS
      WRITE(IU,'(" SLCSET: N",A2,"RPT=",I9)') YDSL%CVER,YDSL%NSLRPT
      WRITE(IU,'(" SLCSET: N",A2,"SPT=",I9)') YDSL%CVER,YDSL%NSLSPT
    ENDIF
  ENDIF

ENDIF

IF(ASSOCIATED(YDSL%MASK_SL1)) DEALLOCATE(YDSL%MASK_SL1)
ALLOCATE(YDSL%MASK_SL1(YDSL%NASLB1+4))
IF(LLP)WRITE(IU,9) 'YDSL%MASK_SL1',SIZE(YDSL%MASK_SL1),SHAPE(YDSL%MASK_SL1)
YDSL%MASK_SL1(:)=0

IF(ASSOCIATED(YDSL%MASK_SL2)) DEALLOCATE(YDSL%MASK_SL2)
ALLOCATE(YDSL%MASK_SL2(YDSL%NASLB1+4))
IF(LLP)WRITE(IU,9) 'YDSL%MASK_SL2',SIZE(YDSL%MASK_SL2),SHAPE(YDSL%MASK_SL2)
YDSL%MASK_SL2(:)=0

IF(ASSOCIATED(YDSL%MASK_SL2A)) DEALLOCATE(YDSL%MASK_SL2A)
ALLOCATE(YDSL%MASK_SL2A(YDSL%NASLB1+4))
IF(LLP)WRITE(IU,9) 'YDSL%MASK_SL2A',SIZE(YDSL%MASK_SL2A),SHAPE(YDSL%MASK_SL2A)
YDSL%MASK_SL2A(:)=0

IF(ASSOCIATED(YDSL%MASK_SL3)) DEALLOCATE(YDSL%MASK_SL3)
ALLOCATE(YDSL%MASK_SL3(YDSL%NASLB1+4))
IF(LLP)WRITE(IU,9) 'YDSL%MASK_SL3',SIZE(YDSL%MASK_SL3),SHAPE(YDSL%MASK_SL3)
YDSL%MASK_SL3(:)=0


9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLCSET',1,ZHOOK_HANDLE)
END SUBROUTINE SLCSET
