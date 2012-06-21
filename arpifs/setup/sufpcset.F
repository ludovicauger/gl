      SUBROUTINE SUFPCSET


      USE YOMCT0   , ONLY : NPRINTLEV,LRPOLE   ,LELAM    ,LMESSP   ,
     &            LOUTPUT  ,LMPDIAG  ,LALLOPR
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NSLPAD   ,NSTA     ,
     &            NONL     ,NFRSTLAT ,NLSTLAT  ,NFPSTA   ,NFPONL   ,
     &            NFPOFF   ,NFPEXT   ,NFPSTLAT ,NFPSTLON ,NFPRSTLAT,
     &            NFPRSTLON,NFPCORE  ,NAFPB1   ,NFRSTLOFF,MYFRSTACTLAT,
     &            MYLSTACTLAT,NPTRFLOFF
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDLON    ,NDLSUR   ,NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMSC2   , ONLY : NFPWIDE
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
      USE YEMGEO   , ONLY : EDELX    ,EDELY

#ifdef DOC

!**** *SUFPCSET * - Routine to initialize parallel environment for FULL-POS
!                   necessary for horizontal interpolations. 
!                   Works with a lateral band of NFPWIDE latitudes in the halo. 

!                   Same computations as in SLCSET but quantities are based
!                   on NFPWIDE instead of NSLWIDE.

!                   For distributed memory computations are DM-local.

!     Purpose.
!     --------
!     initialise communication tables and test for FULL-POS horizontal 
!     interpolations.

!**   Interface.
!     ----------
!        *CALL* *SUFPCSET *

!        Explicit arguments :
!        --------------------
!         none

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls SUFPRSET
!      Is called by SUSC2.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997), after routine SLCSET. 

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     LOCAL:
      REAL ZLSA(1:NDGENL)
      REAL ZLFA(1:NDGENL)
      REAL ZCOS(NDGSAG:NDGENG)
      REAL ZSIN(NDGSAG:NDGENG)

!     ------------------------------------------------------------------

!*       1. COMPUTATION OF NFPSTA,NFPONL,NFPOFF, EVEN IF LMESSP=.F..
!        -----------------------------------------------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

!     IDLSURWEST: number of extra points at start of complete latitude.
!     IDLSUREAST: number of extra points at end of complete latitude.
!     IPERIOD : extra points at start/end of complete latitude to ensure
!               interpolation can be performed correctly
      IDLSURWEST=1
      IDLSUREAST=2
      IPERIOD=IDLSURWEST+IDLSUREAST
      IF (IPERIOD.NE.(NDLSUR-NDLON)) THEN
        CALL ABOR1(' SUFPCSET: IPERIOD AND NDLSUR ARE NOT CONSISTENT')
      ENDIF

      DO JGLLOC=NDGSAL-NFPWIDE,NDGENL+NFPWIDE
        NFPSTA(JGLLOC)=-999999999
        NFPONL(JGLLOC)=-999999999
        NFPOFF(JGLLOC)=-999999999
      ENDDO

      DO JGLGLO=1,NDGLG
        ZSIN(JGLGLO)=RMU(JGLGLO)
        ZCOS(JGLGLO)=SQRT(1.-(RMU(JGLGLO)*RMU(JGLGLO)))
      ENDDO

      IF (LRPOLE) THEN
        IF (NDGSUR.GE.1) THEN
          ZSIN(0)=1.
          ZCOS(0)=1.E-12
          ZSIN(NDGLG+1)=-1.
          ZCOS(NDGLG+1)=1.E-12
        ENDIF   
        DO JS=2,NDGSUR
          ZCOS(1-JS)=ZCOS(JS-1)
          ZSIN(1-JS)=ZSIN(JS-1)
          ZCOS(NDGLG+JS)=ZCOS(NDGLG+2-JS)
          ZSIN(NDGLG+JS)=ZSIN(NDGLG+2-JS)
        ENDDO
      ELSE
        DO JS=1,NDGSUR
          ZCOS(1-JS)=ZCOS(JS)
          ZSIN(1-JS)=ZSIN(JS)
          ZCOS(NDGLG+JS)=ZCOS(NDGLG+1-JS)
          ZSIN(NDGLG+JS)=ZSIN(NDGLG+1-JS)
        ENDDO
      ENDIF

      DO JGLGLO=NFRSTLAT(MYSETA),NLSTLAT(MYSETA)
        IGLLOC=MAX(-NFPWIDE,JGLGLO-NFRSTLOFF)
        IF (NONL(NPTRFLOFF+IGLLOC,MYSETB).GT.0) THEN
          ISS=NSTA(NPTRFLOFF+IGLLOC,MYSETB)
          IFF=ISS+NONL(NPTRFLOFF+IGLLOC,MYSETB)-1
          ZLSA(IGLLOC)=REAL(ISS-1)/REAL(NLOENG(JGLGLO))
          ZLFA(IGLLOC)=REAL(IFF-1)/REAL(NLOENG(JGLGLO))
        ENDIF
      ENDDO

      IPTSET=0

      IFPWM2=MAX(0,NFPWIDE-NDGSUR)
      ZIFPWM2=REAL(IFPWM2)
      IF (LELAM) THEN
        ZDIST=(MIN(EDELX,EDELY)*ZIFPWM2)/RA
      ELSE
        ZDIST=(RPI*ZIFPWM2)/(REAL(NDGLG)+0.5)
      ENDIF

      ILS = MAX(NDGSAG,MYFRSTACTLAT-NFPWIDE)-NFRSTLOFF
      ILF = MIN(NDGENG,MYLSTACTLAT +NFPWIDE)-NFRSTLOFF

!     Loop over my processors lats, -/+ NFPWIDE, but bound by NDGSAG,NDGENG.

      DO JGLLOC=ILS,ILF

        IALS=MAX(MYFRSTACTLAT,JGLLOC+NFRSTLOFF-NFPWIDE)-NFRSTLOFF
        IALF=MIN(MYLSTACTLAT ,JGLLOC+NFRSTLOFF+NFPWIDE)-NFRSTLOFF

        ZMINA=1.0
        ZMAXA=0.0

!       For DM-local latitude JGLLOC, loop -/+ NFPWIDE latitudes to find 
!       max and min angles for my core region.

        DO JGLLOC2=IALS,IALF
          IF( JGLLOC2.LT.1 .OR. JGLLOC2.GT.NDGENL )THEN
            CALL ABOR1(' SUFPCSET: INVALID LOCAL LATITUDE')
          ENDIF
          IF (NONL(NPTRFLOFF+JGLLOC2,MYSETB).GT.0) THEN
            IF (ZLSA(JGLLOC2).LT.ZMINA) THEN
              ZMINA=ZLSA(JGLLOC2)
            ENDIF
            IF (ZLFA(JGLLOC2).GT.ZMAXA) THEN
              ZMAXA=ZLFA(JGLLOC2)
            ENDIF
          ENDIF
        ENDDO

!       For DM-local latitude JGLLOC, loop -/+ NFPWIDE latitudes to find 
!       max angular separation due to overdimension of NDGSUR relative to
!       the number of northern latitudes actually necessary to do 
!       interpolations, and max angular separation for one grid point 
!       (for interpolation grid requirements).

        IALS = MAX(NDGSAG,JGLLOC+NFRSTLOFF-NFPWIDE)-NFRSTLOFF
        IALF = MIN(NDGENG,JGLLOC+NFRSTLOFF+NFPWIDE)-NFRSTLOFF

        Z1GPMAX=0.0
        ZDLMAX=0.0

        DO JGLLOC2=IALS,IALF
          IGLGLO2=JGLLOC2+NFRSTLOFF
          Z1GP=1./REAL(NLOENG(IGLGLO2))
          IF( Z1GP.GT.Z1GPMAX )THEN
            Z1GPMAX=Z1GP
          ENDIF
          ZNUM=COS(ZDIST)-(ZSIN(IGLGLO2)*ZSIN(IGLGLO2))
          ZDEN=ZCOS(IGLGLO2)*ZCOS(IGLGLO2)
          ZRAP=MIN(1.,MAX(0., ZNUM/ZDEN ))
          ZDL=ACOS(ZRAP)/(2.*RPI)
          IF( ZDL.GT.ZDLMAX )THEN
            ZDLMAX=ZDL
          ENDIF
        ENDDO

!       Add 1 grid point for west and east interpolation grid.

        ZANGLE=ZDLMAX+Z1GPMAX
        ZGPTS=ZANGLE*REAL(NLOENG(IGLGLO2))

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
        ZDLSW=REAL(IDLSURWEST)
        ZDLSE=REAL(IDLSUREAST)
        IPTS=INT(ZMINA*REAL(NLOENG(IGLGLO))+ZDLSW+ZBIG)-IBIG
        IPTF=INT(ZMAXA*REAL(NLOENG(IGLGLO))+ZDLSE+ZBIG)-IBIG
!       In Fortran 90 we can replace above 4 lines by these 2.
!       IPTS=FLOOR  (ZMINA*FLOAT(NLOENG(IGLGLO))+ZDLSW)
!       IPTF=CEILING(ZMAXA*FLOAT(NLOENG(IGLGLO))+ZDLSE-1)

!       Rotate to other side if mimic lats.

        IF( IGLGLO.LT.1 .OR. IGLGLO.GT.NDGLG )THEN
          IF( IPTS.GT.NLOENG(IGLGLO)/2 )THEN
            IPTS=IPTS-NLOENG(IGLGLO)/2
            IPTF=IPTF-NLOENG(IGLGLO)/2
          ELSE
            IPTS=IPTS+NLOENG(IGLGLO)/2
            IPTF=IPTF+NLOENG(IGLGLO)/2
          ENDIF
        ENDIF

!       Set NFPSTA and NONL to cover halo plus core area, but never more than
!       a whole latitude. Also force whole latitudes for polar latitudes. If
!       halo covers whole latitude then modify ZANGLE and ZGPTS to indicate
!       this on output.

        IFPPAD=NSLPAD

!       Leave IFPPAD space either side of start and end points, which
!       will be left initialised to a huge number to trap halo problems
!       should they occur in the future.

        IF( IPTF-IPTS+1.GE.NLOENG(IGLGLO) .OR.
     &      (IGLGLO.LE.1+(NFPWIDE-1).OR.
     &       IGLGLO.LE.NDGLG-(NFPWIDE-1)) )THEN
          NFPSTA(JGLLOC)=1
          NFPONL(JGLLOC)=NLOENG(IGLGLO)
          NFPOFF(JGLLOC)=IPTSET+IFPPAD+1
          IPTSET=IPTSET+NLOENG(IGLGLO)+IPERIOD+IFPPAD*2
          ZANGLE=1.0
          ZGPTS=NLOENG(IGLGLO)
        ELSE
          NFPSTA(JGLLOC)=IPTS
          NFPONL(JGLLOC)=IPTF-IPTS+1
          NFPOFF(JGLLOC)=IPTSET+IFPPAD
          IPTSET=IPTSET+NFPONL(JGLLOC)+IFPPAD*2
        ENDIF

!       optional diagnostic output

        IF( LOUTPUT.AND.LMPDIAG )THEN
          WRITE(NULOUT,'(" SUFPCSET INFO: DM-LOCAL LAT=",I3,
     &      " NFPSTA=",I5,
     &      " NFPONL=",I5," NFPOFF=",I8," ZDLMAX=",F10.5,
     &      " Z1GPMAX=",F10.5," ZANGLE=",F10.5," ZGPTS=",F10.5)')
     &      IGLGLO,NFPSTA(JGLLOC),NFPONL(JGLLOC),NFPOFF(JGLLOC),
     &      ZDLMAX,Z1GPMAX,ZANGLE,ZGPTS
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       2. COMPUTATION OF NFPCORE, ONLY IF LMESSP=.T.:
!           (position of core points in FULL-POS interpolation buffer).
!        --------------------------------------------------------------

      IF(LMESSP) THEN

        IROFINC=0
        IGLLOC=1
        IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)

        DO JNUM=1,NGPTOT,NPROMA
          ICEND=MIN(JNUM-1+NPROMA,NGPTOT)
          DO JROF=JNUM,ICEND
            IF (IGPREM.EQ.0) THEN
 299          IGLLOC=IGLLOC+1
              IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)
              IF (IGPREM.LE.0) GOTO 299
              IROFINC=IROFINC+IPERIOD
            ENDIF
            IGPREM=IGPREM-1
            IROFINC=NFPOFF(IGLLOC)+
     &              NONL(NPTRFLOFF+IGLLOC,MYSETB)-IGPREM-1+
     &              NSTA(NPTRFLOFF+IGLLOC,MYSETB)-NFPSTA(IGLLOC)-JROF
            NFPCORE(JROF)=IROFINC+1+JROF
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       3. COMPUTATION OF NFPEXT, EVEN IF LMESSP=.F.:
!           (data structure used by routine FPSCAW).
!        --------------------------------------------------------------

      IF (LMESSP) THEN

        DO JGLLOC= 1-NFPWIDE,NDGENL+NFPWIDE
          DO JLON=1-NDLON,NDLON+NDLON
            NFPEXT(JLON,JGLLOC)=-999999999
          ENDDO
        ENDDO

        DO JGLGLO=NFRSTLAT(MYSETA)-NFPWIDE,NLSTLAT(MYSETA)+NFPWIDE
          IF( JGLGLO.GE.NDGSAG .AND. JGLGLO.LE.NDGENG )THEN
            IGLLOC=JGLGLO-NFRSTLAT(MYSETA)+1
            DO JLON=1-NDLON,NDLON+NDLON
              ILON=JLON
              IF( JGLGLO.LT.1 .OR. JGLGLO.GT.NDGLG )THEN
                ILON=ILON+NLOENG(JGLGLO)/2
              ENDIF
              ILON=MOD(ILON-NFPSTA(IGLLOC)+NLOENG(JGLGLO),
     &         NLOENG(JGLGLO))+1
              IF (NFPSTA(IGLLOC).EQ.1.AND.
     &            NFPONL(IGLLOC).EQ.NLOENG(JGLGLO).AND.
     &            ILON.EQ.NLOENG(JGLGLO)) THEN
                ILON=0
              ENDIF
              NFPEXT(JLON,IGLLOC)=ILON
              IF (LOUTPUT.AND.LMPDIAG) THEN
                WRITE(NULOUT,'(
     &            " SUFPCSET: JGLGLO,IGLLOC,NFPEXT(JLON,IGLLOC)=",
     &            3(2X,I12))') JGLGLO,IGLLOC,NFPEXT(JLON,IGLLOC)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JGL=NDGSAG,NDGENG
          DO JLON=1-IDLSURWEST,NDLON+IDLSUREAST
            NFPEXT(JLON,JGL)=JLON
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       4. COMPUTATION OF NAFPB1, EVEN IF LMESSP=.F.:
!           THEN ALLOCATE SOME ARRAYS AND CALL SUFPRSET IF LMESSP=.T..
!        -------------------------------------------------------------

      NAFPB1=IPTSET
!     Modify NAFPB1 to avoid bad values for bank conflicts
!     choice of '225' is empirical.
      IF(MOD(NAFPB1,512).EQ.0) THEN
        NAFPB1=NAFPB1+225
      ELSE
        NAFPB1=((NAFPB1-1)/512 +1 ) * 512 +225
      ENDIF
      WRITE(NULOUT,'('' NAFPB1 = '',I7)') NAFPB1

      IF (LMESSP.AND.NFPWIDE.GT.0) THEN

        ALLOCATE(NFPSTLAT(2*NAFPB1))
        IF(LLP)WRITE(IU,9) 'NFPSTLAT ',SIZE(NFPSTLAT ),SHAPE(NFPSTLAT )
        ALLOCATE(NFPSTLON(2*NAFPB1))
        IF(LLP)WRITE(IU,9) 'NFPSTLON ',SIZE(NFPSTLON ),SHAPE(NFPSTLON )
        ALLOCATE(NFPRSTLAT(NAFPB1))
        IF(LLP)WRITE(IU,9) 'NFPRSTLAT',SIZE(NFPRSTLAT),SHAPE(NFPRSTLAT)
        ALLOCATE(NFPRSTLON(NAFPB1))
        IF(LLP)WRITE(IU,9) 'NFPRSTLON',SIZE(NFPRSTLON),SHAPE(NFPRSTLON)

        CALL SUFPRSET

      ENDIF

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPCSET 
