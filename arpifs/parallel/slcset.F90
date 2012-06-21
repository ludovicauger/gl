SUBROUTINE SLCSET(CDSL,KSLWIDE,KSLRPTSUR,KSLSPTSUR,&
   &KSLSTA,KSLONL,KSLOFF,KSLEXT,KSLCORE,KASLB1,&
   &KSLPROCS,KSLMPBUFSZ,KSLRPT,KSLSPT,&
   &KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,KMAP,KMAPLEN)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LOUTPUT  ,LMPDIAG  ,LALLOPR  ,&
            &LELAM    ,LSLAG   ,NCONF
USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NSLPAD   ,NSTA     ,&
            &NONL     ,NFRSTLAT ,NLSTLAT  ,&
            &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,NPTRFLOFF
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUXG   ,NDLON    ,NDLSUR   ,&
            &NPROMA   ,NDSUR1   ,NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI      ,RA
USE YOMLEG   , ONLY : RMU      ,RSQM2
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOT_CAP
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMSLREP , ONLY : NSLMAP   ,RSASIGN

#ifdef DOC

!**** *SLCSET * - Routine to initialize parallel environment
!                 necessary for horizontal interpolations. 
!                 Works with a lateral band of KSLWIDE latitudes in the halo. 

!                 Called only if DM code.
!                 For distributed memory computations are DM-local.

!     Purpose.
!     --------
!     initialise communication tables and test for horizontal 
!     interpolations.

!     Additional remarks for ALADIN:
!     - For the semi-Lagrangian or the observations interpolations the
!       calculations concern the sub-domain C+I; the consequence is that
!       NGPTOT_CAP and NDGUXG are used instead of NGPTOT and NDGENG 
!       (NGPTOT_CAP < or = NGPTOT; NDGUXG < or = NDGENG).
!     - For FULL-POS interpolations the 
!       calculations concern the whole domain C+I+E
!     - This program assumes that in ALADIN: NDGSAG=NDGSAL=1, NDGENG=NDGLG,
!       NLOENG(jgl)=NDLON for all latitudes, so simplications using
!       hard coded NDLON are not made in order to make the code as common
!       as possible between ARPEGE and ALADIN.

!**   Interface.
!     ----------
!        *CALL* *SLCSET *

!        Explicit arguments :
!        --------------------
!         INPUT:
!          CDSL        - two letter code, ex:
!                        'SL': initialisation of environment based on NSLWIDE.
!                        'FP': initialisation of environment based on NFPWIDE.
!          KSLWIDE     - number of rows the model lagged part runs behind.
!          KSLRPTSUR   - integer > or = KSLRPT already computed in SUSC2.
!          KSLSPTSUR   - integer > or = KSLSPT already computed in SUSC2.

!         OUTPUT:
!          KSLSTA      - interpolation buffer start position of grid columns.
!          KSLONL      - interpolation buffer number of grid column on latitudes
!          KSLOFF      - interpolation buffer offset to start of each row in.
!          KSLEXT      - pointer that makes sure addressing of points in the 
!                        east-west extension zone is correct. 
!                        It also handles the half
!                        latitude shift of extension latitudes at the poles.
!          KSLCORE     - pointer to this processors core region points
!                        within the interpolation buffer.
!          KASLB1      - local inner dimension of interpolation buffer.
!          KSLPROCS    - number of processors to communicate with.
!          KSLMPBUFSZ  - communications buffer size.
!          KSLRPT      - dimension for KSLRECVPOS.
!                        The number of columns received from other PE's when
!                        computing the halo for interpolations.
!          KSLSPT      - dimension for KSLSENDPOS.
!                        The number of columns sent to other PE's when
!                        computing the halo for interpolations.
!          KSLSENDPOS  - the addresses within the interpolation buffer
!                        of point sent from this PE.
!                        Computed only if NPROC > 1.
!          KSLRECVPOS  - the addresses within the interpolation buffer
!                        of point received on this PE.
!                        Computed only if NPROC > 1.
!          KSENDPTR    - pointer to the first point for each of the PE's
!                        that has to receive interpolation halo-data from
!                        this. Used for addressing KSLSENDPOS().
!                        Computed only if NPROC > 1.
!          KRECVPTR    - pointer to the first point for each of the PE's
!                        that are sending interpolation halo-data to this PE.
!                        Used for addressing KSLRECVPOS().
!                        Computed only if NPROC > 1.
!          KSLCOMM     - list of the processors this processor has to 
!                        communicate with.
!                        Computed only if NPROC > 1.
!          KMAP        - Halo map info for SL adjoint reproducibility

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        K. YESSAD (JAN 1998): merge of old routines SLCSET of Lars ISAKSEN 
!         and SUFPCSET.
!        K. YESSAD (MAY 1998): additional cleaning.
!        K. YESSAD (JUNE 1998): adaptation to ALADIN;
!         merge of SLCSET and ESLCSET.
!        G. Mozdzynski (July 2000): bit reproducibility support
!        A. Bogatchev (April 2002): fixed bug for IALFGLO in LELAM case

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY:
CHARACTER*2,INTENT(IN) :: CDSL
INTEGER_M, INTENT(IN) :: KSLWIDE
INTEGER_M, INTENT(IN) :: KSLRPTSUR,KSLSPTSUR
INTEGER_M, INTENT(OUT) :: KSLSTA(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M, INTENT(OUT) :: KSLONL(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M, INTENT(OUT) :: KSLOFF(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M, INTENT(OUT) ::&
 &KSLEXT(1-NDLON:NDLON+NDLON,1-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M, INTENT(OUT) :: KSLCORE(NGPTOT)
INTEGER_M, INTENT(OUT) :: KASLB1
INTEGER_M, INTENT(OUT) :: KSLPROCS
INTEGER_M, INTENT(OUT) :: KSLMPBUFSZ
INTEGER_M, INTENT(OUT) :: KSLRPT,KSLSPT
INTEGER_M, INTENT(OUT) :: KSLSENDPOS(KSLSPTSUR)
INTEGER_M, INTENT(OUT) :: KSLRECVPOS(KSLRPTSUR)
INTEGER_M, INTENT(OUT) :: KSENDPTR(NPROC+1)
INTEGER_M, INTENT(OUT) :: KRECVPTR(NPROC+1)
INTEGER_M, INTENT(OUT) :: KSLCOMM(NPROC)
INTEGER_M, INTENT(OUT) :: KMAP(4,NDGLG)
INTEGER_M, INTENT(OUT) :: KMAPLEN

!     LOCAL:
REAL_B :: ZLSA(1:NDGENL)
REAL_B :: ZLFA(1:NDGENL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IALF, IALFGLO, IALS, IALSGLO, IBIG, ICEND,&
             &IDGENG, IDLSUREAST, IDLSURWEST, IFF, IGLGLO, &
             &IGLLOC, IGPREM, IGPTOT, ILF, ILON, ILS, IPERIOD, &
             &IPTF, IPTS, IPTSET, IROFINC, ISLPAD, ISLWM2, &
             &ISS, IU, JGLGLO, JGLGLO2, JGLLOC, JGLLOC2, &
             &JLON, JNUM, JROC, JROF, JLP, IPT, ILPT, IST, IEND, &
             &JFLD, IGLSLOC, IGLSGLO

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOND, LLP, LLNOR, LLSUD

!     LOCAL REAL SCALARS
REAL_B :: Z1GP, Z1GPMAX, ZANGLE, ZBIG, ZDEN, ZDIST,&
          &ZDL, ZDLMAX, ZDLSE, ZDLSW, ZGPTS, ZISLWM2, &
          &ZMAXA, ZMINA, ZNUM, ZRAP


!     ------------------------------------------------------------------

!*       1. COMPUTATION OF KSLSTA,KSLONL,KSLOFF.
!        ---------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
KMAPLEN=0

IF (LELAM .AND. CDSL == 'SL') THEN
  IDGENG=NDGUXG
  IGPTOT=NGPTOT_CAP
ELSE
  IDGENG=NDGENG
  IGPTOT=NGPTOT
ENDIF

!     IDLSURWEST: number of extra points at start of complete latitude.
!     IDLSUREAST: number of extra points at end of complete latitude.
!     IPERIOD : extra points at start/end of complete latitude to ensure
!               interpolation can be performed correctly
IDLSURWEST=1
IDLSUREAST=2
IF (NDLON == 1) THEN
  IPERIOD=NDSUR1
ELSE
  IPERIOD=IDLSURWEST+IDLSUREAST
ENDIF
IF (IPERIOD /= (NDLSUR-NDLON)) THEN
  CALL ABOR1(' SLCSET: IPERIOD AND NDLSUR ARE NOT CONSISTENT')
ENDIF

DO JGLLOC=NDGSAL-KSLWIDE,NDGENL+KSLWIDE
  KSLSTA(JGLLOC)=-999999999
  KSLONL(JGLLOC)=-999999999
  KSLOFF(JGLLOC)=-999999999
ENDDO

DO JGLGLO=NFRSTLAT(MYSETA),NLSTLAT(MYSETA)
  IGLLOC=MAX(-KSLWIDE,JGLGLO-NFRSTLOFF)
  IF (NONL(NPTRFLOFF+IGLLOC,MYSETB) > 0) THEN
    ISS=NSTA(NPTRFLOFF+IGLLOC,MYSETB)
    IFF=ISS+NONL(NPTRFLOFF+IGLLOC,MYSETB)-1
    ZLSA(IGLLOC)=REAL(ISS-1,JPRB)/REAL(NLOENG(JGLGLO),JPRB)
    ZLFA(IGLLOC)=REAL(IFF-1,JPRB)/REAL(NLOENG(JGLGLO),JPRB)
  ENDIF
ENDDO

IPTSET=0

ISLWM2=KSLWIDE-NDGSUR+1
ZISLWM2=REAL(ISLWM2,JPRB)

!OCL  NOPREEX
IF (LELAM) THEN
  ZDIST=(MIN(EDELX,EDELY)*ZISLWM2)/RA
ELSE
  ZDIST=(RPI*ZISLWM2)/(REAL(NDGLG,JPRB)+_HALF_)
ENDIF

ILS = MAX(NDGSAG,MYFRSTACTLAT-KSLWIDE)-NFRSTLOFF
ILF = MIN(IDGENG,MYLSTACTLAT +KSLWIDE)-NFRSTLOFF

!     Loop over my processors lats, -/+ KSLWIDE, but bound by NDGSAG,IDGENG.

DO JGLLOC=ILS,ILF

  IALS=MAX(MYFRSTACTLAT,JGLLOC+NFRSTLOFF-KSLWIDE)-NFRSTLOFF
  IALF=MIN(MYLSTACTLAT ,JGLLOC+NFRSTLOFF+KSLWIDE)-NFRSTLOFF
  IF( IALS < 1.OR. IALS > NDGENL )THEN
    CALL ABOR1(' SLCSET: INVALID STARTING LOCAL LATITUDE IALS')
  ENDIF
  IF( IALF < 1.OR. IALF > NDGENL )THEN
    CALL ABOR1(' SLCSET: INVALID ENDING LOCAL LATITUDE IALF')
  ENDIF

  ZMINA=_ONE_
  ZMAXA=_ZERO_

!       For DM-local latitude JGLLOC, loop -/+ KSLWIDE latitudes to find 
!       max and min angles for my core region.

  DO JGLLOC2=IALS,IALF
    IF (NONL(NPTRFLOFF+JGLLOC2,MYSETB) > 0) THEN
      ZMINA=MIN(ZMINA,ZLSA(JGLLOC2))
      ZMAXA=MAX(ZMAXA,ZLFA(JGLLOC2))
    ENDIF
  ENDDO

!       For DM-local latitude JGLLOC, loop -/+ KSLWIDE latitudes to find 
!       max angular separation due to overdimension of NDGSUR relative to
!       the number of northern latitudes actually necessary to do 
!       interpolations, and max angular separation for one grid point 
!       (for interpolation grid requirements).

  IF (LELAM) THEN

    Z1GPMAX=_ONE_/REAL(NDLON,JPRB)
    ZDLMAX=ZDIST
    IALFGLO = 1

  ELSE

    IALSGLO = MAX(NDGSAG,JGLLOC+NFRSTLOFF-KSLWIDE)
    IALFGLO = MIN(IDGENG,JGLLOC+NFRSTLOFF+KSLWIDE)

    Z1GPMAX=_ZERO_
    ZDLMAX=_ZERO_

    DO JGLGLO2=IALSGLO,IALFGLO
      Z1GP=_ONE_/REAL(NLOENG(JGLGLO2),JPRB)
      Z1GPMAX=MAX(Z1GPMAX,Z1GP)
      ZNUM=COS(ZDIST)-(RMU(JGLGLO2)*RMU(JGLGLO2))
      ZDEN=RSQM2(JGLGLO2)*RSQM2(JGLGLO2)
      ZRAP=MIN(_ONE_,MAX(_ZERO_, ZNUM/ZDEN ))
      ZDL=ACOS(ZRAP)/(_TWO_*RPI)
      ZDLMAX=MAX(ZDLMAX,ZDL)
    ENDDO

  ENDIF

!       Add 1 grid point for west and east interpolation grid.

  ZANGLE=ZDLMAX+Z1GPMAX
  ZGPTS=ZANGLE*REAL(NLOENG(IALFGLO),JPRB)

  ZMINA=ZMINA-ZANGLE
  ZMAXA=ZMAXA+ZANGLE

!       Find latitude fraction and correct to ensure enough points present 
!       for interpolation requirements.

!       Add 1.0 as 1 was subtracted earlier as part of angular calc
!       note IPTS will truncate to nearest westerly grid point
!       for IPTF add further 1.0 to force to nearest easterly grid point.

  IBIG=1000000
  ZBIG=IBIG
  IGLGLO=JGLLOC+NFRSTLOFF
  ZDLSW=REAL(IDLSURWEST,JPRB)
  ZDLSE=REAL(IDLSUREAST,JPRB)
  IPTS=INT(ZMINA*REAL(NLOENG(IGLGLO),JPRB)+ZDLSW+ZBIG)-IBIG
  IPTF=INT(ZMAXA*REAL(NLOENG(IGLGLO),JPRB)+ZDLSE+ZBIG)-IBIG
!       In Fortran 90 we can replace above 4 lines by these 2.
!       IPTS=FLOOR  (ZMINA*REAL(NLOENG(IGLGLO))+ZDLSW)
!       IPTF=CEILING(ZMAXA*REAL(NLOENG(IGLGLO))+ZDLSE-1)

!       Rotate to other side if mimic lats (for ARPEGE only).

  IF( (.NOT.LELAM) .AND. (IGLGLO < 1.OR. IGLGLO > NDGLG) )THEN
    IF( IPTS > NLOENG(IGLGLO)/2 )THEN
      IPTS=IPTS-NLOENG(IGLGLO)/2
      IPTF=IPTF-NLOENG(IGLGLO)/2
    ELSE
      IPTS=IPTS+NLOENG(IGLGLO)/2
      IPTF=IPTF+NLOENG(IGLGLO)/2
    ENDIF
  ENDIF

!       Set KSLSTA and NONL to cover halo plus core area, but never more than
!       a whole latitude. Also force whole latitudes for polar latitudes. If
!       halo covers whole latitude then modify ZANGLE and ZGPTS to indicate
!       this on output.

  ISLPAD=NSLPAD

!       Leave ISLPAD space either side of start and end points, which
!       will be left initialised to a huge number to trap halo problems
!       should they occur in the future.

  IF (LELAM) THEN
    LLCOND=IPTF-IPTS+1 >= NLOENG(IGLGLO)
  ELSE
    LLCOND=IPTF-IPTS+1 >= NLOENG(IGLGLO) .OR.&
     &(IGLGLO <= 1+(KSLWIDE-1).OR.&
     &IGLGLO >= NDGLG-(KSLWIDE-1))
  ENDIF


  IF (LLCOND) THEN
    KSLSTA(JGLLOC)=1
    KSLONL(JGLLOC)=NLOENG(IGLGLO)
    KSLOFF(JGLLOC)=IPTSET+ISLPAD+1
    IPTSET=IPTSET+NLOENG(IGLGLO)+IPERIOD+ISLPAD*2
    ZANGLE=_ONE_
    ZGPTS=NLOENG(IGLGLO)
  ELSE
    KSLSTA(JGLLOC)=IPTS
    KSLONL(JGLLOC)=IPTF-IPTS+1
    KSLOFF(JGLLOC)=IPTSET+ISLPAD
    IPTSET=IPTSET+KSLONL(JGLLOC)+ISLPAD*2
  ENDIF

  IF( IGLGLO>=1.AND.IGLGLO<=NDGLG )THEN
    KMAPLEN=KMAPLEN+1
    IF( KMAPLEN > NDGLG ) CALL ABOR1('SLCSET: KMAPLEN > NDGLG')
    KMAP(1,KMAPLEN)=IGLGLO
    KMAP(2,KMAPLEN)=KSLSTA(JGLLOC)
    KMAP(3,KMAPLEN)=KSLONL(JGLLOC)
    KMAP(4,KMAPLEN)=KSLOFF(JGLLOC)
  ENDIF

!       optional diagnostic output

  IF( LOUTPUT.AND.LMPDIAG )THEN
    WRITE(NULOUT,'(" SLCSET INFO: DM-LOCAL LAT=",I3,&
     &" N",A2,"STA=",I5,&
     &" N",A2,"ONL=",I5,&
     &" N",A2,"OFF=",I8,&
     &" ZDLMAX=",F10.5,&
     &" Z1GPMAX=",F10.5," ZANGLE=",F10.5," ZGPTS=",F10.5)')&
     &IGLGLO,&
     &CDSL,KSLSTA(JGLLOC),CDSL,KSLONL(JGLLOC),CDSL,KSLOFF(JGLLOC),&
     &ZDLMAX,Z1GPMAX,ZANGLE,ZGPTS
    CALL FLUSH(NULOUT)
  ENDIF

ENDDO

IF( CDSL == 'OB' )THEN
  WRITE(NULOUT,'("SLCSET: INITIALISATION COMPLETE FOR CDSL=OB")')
  RETURN
ENDIF

!     ------------------------------------------------------------------

!*       2. COMPUTATION OF KSLCORE:
!           (position of core points in interpolation buffer).
!        -----------------------------------------------------

IROFINC=0
IGLLOC=1
IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)

DO JNUM=1,IGPTOT,NPROMA
  ICEND=MIN(JNUM-1+NPROMA,IGPTOT)
  DO JROF=JNUM,ICEND
    IF (IGPREM == 0) THEN
      IGLLOC=IGLLOC+1
      IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)
      DO WHILE (IGPREM <= 0)
        IGLLOC=IGLLOC+1
        IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)
      ENDDO
      IROFINC=IROFINC+IPERIOD
    ENDIF
    IGPREM=IGPREM-1
    IROFINC=KSLOFF(IGLLOC)+&
     &NONL(NPTRFLOFF+IGLLOC,MYSETB)-IGPREM-1+&
     &NSTA(NPTRFLOFF+IGLLOC,MYSETB)-KSLSTA(IGLLOC)-JROF
    KSLCORE(JROF)=IROFINC+1+JROF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3. COMPUTATION OF KSLEXT:
!           (data structure used by routines LASCAW, FPSCAW).
!        ----------------------------------------------------

DO JGLLOC= 1-KSLWIDE,NDGENL+KSLWIDE
  DO JLON=1-NDLON,NDLON+NDLON
    KSLEXT(JLON,JGLLOC)=-999999999
  ENDDO
ENDDO

DO JGLGLO=MAX(NDGSAG,NFRSTLAT(MYSETA)-KSLWIDE)&
         &,MIN(IDGENG,NLSTLAT(MYSETA)+KSLWIDE)
  IGLLOC=JGLGLO-NFRSTLAT(MYSETA)+1
  DO JLON=1-NDLON,NDLON+NDLON
    ILON=JLON
    IF( (.NOT.LELAM).AND.(JGLGLO < 1.OR. JGLGLO > NDGLG) )THEN
      ILON=ILON+NLOENG(JGLGLO)/2
    ENDIF
    ILON=MOD(ILON-KSLSTA(IGLLOC)+NLOENG(JGLGLO),NLOENG(JGLGLO))+1
    IF (KSLSTA(IGLLOC) == 1.AND.&
     &KSLONL(IGLLOC) == NLOENG(JGLGLO).AND.&
     &ILON == NLOENG(JGLGLO)) THEN
      ILON=0
    ENDIF
    KSLEXT(JLON,IGLLOC)=ILON
    IF (LOUTPUT.AND.LMPDIAG) THEN
      WRITE(NULOUT,'(&
       &" SLCSET: JLON,JGLGLO,IGLLOC,N",A2,"EXT(JLON,IGLLOC)=",&
       &4(2X,I6))') CDSL,JLON,JGLGLO,IGLLOC,KSLEXT(JLON,IGLLOC)
    ENDIF
  ENDDO
ENDDO
IF (LOUTPUT.AND.LMPDIAG) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       4. COMPUTATION OF KASLB1:
!           THEN CALL SLRSET IF NPROC > 1.
!        ---------------------------------------------

KASLB1=IPTSET
!     Modify KASLB1 to avoid bad values for bank conflicts
!     choice of '27' is empirical(good for both vpp700 and vpp5000).
IF(MOD(KASLB1,512) == 0) THEN
  KASLB1=KASLB1+27
ELSE
  KASLB1=((KASLB1-1)/512 +1 ) * 512 +27
ENDIF
IF(LLP) WRITE(NULOUT,'(" NA",A2,"B1 = ",I7)') CDSL,KASLB1

!
!     Allocate NSLMAP and RSASIGN (required for SL adjoint)
!
!     NSLMAP is initialised to values so that SL buffer points are unique
!     
!     RSASIGN is initialised to handle symmetric and antisymmetric
!     properties of fields at polar latitudes
!       RSASIGN(:,1)= 1.0  (for fields where RPARSL1 = 1.0)
!       RSASIGN(:,2)= 1.0  (for non mirror latitudes)
!                   =-1.0  (for mirror latitudes)
! 

IF ( CDSL == 'AD'.AND.LSLAG.AND.(NCONF == 131.OR.NCONF == 401) ) THEN
  ALLOCATE(NSLMAP(KASLB1*(NFLEVG+2)))
  IF (LLP) WRITE(NULOUT,9) 'NSLMAP ',SIZE(NSLMAP),SHAPE(NSLMAP)
  ALLOCATE(RSASIGN(KASLB1,2))
  IF (LLP) WRITE(NULOUT,9) 'RSASIGN',SIZE(RSASIGN),SHAPE(RSASIGN)
  DO JROF=1,KASLB1*(NFLEVG+2)
    NSLMAP(JROF)=JROF
  ENDDO
  DO JFLD=1,KASLB1
    RSASIGN(JFLD,1)=_ONE_
    RSASIGN(JFLD,2)=_ONE_
  ENDDO
!     ** Search through all latitudes within halo region.
  DO JGLLOC=ILS,ILF
    IGLGLO=JGLLOC+NFRSTLOFF
    LLNOR=(IGLGLO >= NDGSAG).AND.(IGLGLO <= 0)
    LLSUD=(IGLGLO >= NDGLG+1).AND.(IGLGLO <= NDGENG)
    IF (LLNOR.OR.LLSUD) THEN
      IF (LLNOR) IGLSGLO=1-IGLGLO
      IF (LLSUD) IGLSGLO=2*NDGLG+1-IGLGLO
!         * Local view 
      IGLLOC=IGLGLO-NFRSTLOFF
      IGLSLOC=IGLSGLO-NFRSTLOFF
!         * Determine which mirror points come from this processors core region.
      DO JLP=KSLSTA(IGLLOC),KSLONL(IGLLOC)+KSLSTA(IGLLOC)-1
        ILPT=MOD(JLP-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
        IPT =KSLOFF(IGLLOC)+&
         &MOD(ILPT-KSLSTA(IGLLOC)+NLOENG(IGLGLO),NLOENG(IGLGLO))
        IPTF=KSLOFF(IGLSLOC)+&
         &MOD(ILPT-KSLSTA(IGLSLOC)+NLOENG(IGLSGLO),NLOENG(IGLSGLO))
!           Mark which mirrored latitudes points close to the poles require 
!           correction for symmetric and antisymmetric properties
        RSASIGN(IPT+1,2)=-_ONE_
!           Remap mirror points that are located on this processor
        IF ( (KSLOFF(IGLSLOC) <= IPTF).AND.&
         &(IPTF <= KSLOFF(IGLSLOC)+KSLONL(IGLSLOC)-1) ) THEN
          DO JFLD=1,NFLEVG+2
            NSLMAP((JFLD-1)*KASLB1+IPT+1)=(JFLD-1)*KASLB1+IPTF+1
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  DO JGLLOC=ILS,ILF
    IF (NLOENG(JGLLOC+NFRSTLOFF) == KSLONL(JGLLOC)) THEN
      IST =KSLOFF(JGLLOC)-1
      IEND=KSLOFF(JGLLOC)+NLOENG(JGLLOC+NFRSTLOFF)
!         Remap 3 point latitudinal extensions
      DO JFLD=1,NFLEVG+2
        NSLMAP((JFLD-1)*KASLB1+IEND+2)=NSLMAP((JFLD-1)*KASLB1+IST+3)
        NSLMAP((JFLD-1)*KASLB1+IEND+1)=NSLMAP((JFLD-1)*KASLB1+IST+2)
        NSLMAP((JFLD-1)*KASLB1+IST +1)=NSLMAP((JFLD-1)*KASLB1+IEND )
      ENDDO
    ENDIF
  ENDDO
  DO JGLLOC=ILS,ILF
    IF (NLOENG(JGLLOC+NFRSTLOFF) == KSLONL(JGLLOC)) THEN
      IST =KSLOFF(JGLLOC)-1
      IEND=KSLOFF(JGLLOC)+NLOENG(JGLLOC+NFRSTLOFF)
!         Make 3 point latitudinal extensions consistent
      RSASIGN(IEND+2,2)=RSASIGN(IST+3,2)
      RSASIGN(IEND+1,2)=RSASIGN(IST+2,2)
      RSASIGN(IST +1,2)=RSASIGN(IEND ,2)
    ENDIF
  ENDDO
! DO JROF=1,KASLB1
!   WRITE(NULOUT,'("SLCSET: SLBUF POINT ",I10," IS REMAPPED TO ",I10)')&
!    &JROF,NSLMAP(JROF)
! ENDDO
! DO JROF=1,KASLB1
!   WRITE(NULOUT,'("SLCSET: RSASIGN(n,2) POINT ",I10," HAS SIGN ",E10.3)')&
!    &JROF,RSASIGN(JROF,2)
! ENDDO
ENDIF

IF (KSLWIDE > 0) THEN

  IF (NPROC > 1) THEN
    CALL SLRSET(CDSL,KSLWIDE,KASLB1,KSLRPTSUR,KSLSPTSUR,&
     &KSLSTA,KSLONL,KSLOFF,&
     &KSLPROCS,KSLMPBUFSZ,KSLRPT,KSLSPT,&
     &KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM)
!         Check that KASLB1 is big enough to contain communication data
    DO JROC=1,KSLPROCS
      IF(KSENDPTR(JROC+1)-KSENDPTR(JROC) > KASLB1) THEN
        WRITE(NULOUT,*) ' SLCSET: KASLB1 too small',&
         &KSENDPTR(JROC+1)-KSENDPTR(JROC),&
         &' required, but the value is ',KASLB1
        CALL ABOR1('SLCSET: KASLB1 too small')
      ENDIF
    ENDDO
  ELSE
!         KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM are useless.
    KSLPROCS=0
    KSLMPBUFSZ=0
    KSLRPT=0
    KSLSPT=0
    IF (LOUTPUT) THEN
      WRITE(IU,'(" SLCSET: N",A2,"PROCS=",I6)') CDSL,KSLPROCS
      WRITE(IU,'(" SLCSET: N",A2,"MPBUFSZ=",I9)') CDSL,KSLMPBUFSZ
      WRITE(IU,'(" SLCSET: N",A2,"RPT=",I9)') CDSL,KSLRPT
      WRITE(IU,'(" SLCSET: N",A2,"SPT=",I9)') CDSL,KSLSPT
    ENDIF
  ENDIF

ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SLCSET
