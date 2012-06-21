      SUBROUTINE SLCSET(CDSL,KSLWIDE,KSLRPTSUR,KSLSPTSUR,
     &   KSLSTA,KSLONL,KSLOFF,KSLEXT,KSLCORE,KASLB1,
     &   KSLPROCS,KSLMPBUFSZ,KSLRPT,KSLSPT,
     &   KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM)


      USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LOUTPUT  ,
     &            LMPDIAG  ,LALLOPR  ,LELAM
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NSLPAD   ,NSTA     ,
     &            NONL     ,NFRSTLAT ,NLSTLAT  ,
     &            NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,NPTRFLOFF
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDGUXG   ,NDLON    ,NDLSUR   ,
     &            NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMLEG   , ONLY : RMU      ,RSQM2
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTA
      USE YEMGEO   , ONLY : EDELX    ,EDELY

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
!       NGPTOTA and NDGUXG are used instead of NGPTOT and NDGENG 
!       (NGPTOTA < or = NGPTOT; NDGUXG < or = NDGENG).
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

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     DUMMY:
      CHARACTER*2,INTENT(IN) :: CDSL
      INTEGER, INTENT(IN) :: KSLWIDE
      INTEGER, INTENT(IN) :: KSLRPTSUR,KSLSPTSUR
      INTEGER, INTENT(OUT) :: KSLSTA(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(OUT) :: KSLONL(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(OUT) :: KSLOFF(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(OUT) :: 
     & KSLEXT(1-NDLON:NDLON+NDLON,1-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(OUT) :: KSLCORE(NGPTOT)
      INTEGER, INTENT(OUT) :: KASLB1
      INTEGER, INTENT(OUT) :: KSLPROCS
      INTEGER, INTENT(OUT) :: KSLMPBUFSZ
      INTEGER, INTENT(OUT) :: KSLRPT,KSLSPT
      INTEGER, INTENT(OUT) :: KSLSENDPOS(KSLSPTSUR)
      INTEGER, INTENT(OUT) :: KSLRECVPOS(KSLRPTSUR)
      INTEGER, INTENT(OUT) :: KSENDPTR(NPROC+1)
      INTEGER, INTENT(OUT) :: KRECVPTR(NPROC+1)
      INTEGER, INTENT(OUT) :: KSLCOMM(NPROC)

!     LOCAL:
      REAL ZLSA(1:NDGENL)
      REAL ZLFA(1:NDGENL)

!     ------------------------------------------------------------------

!*       1. COMPUTATION OF KSLSTA,KSLONL,KSLOFF.
!        ---------------------------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

      IF (LELAM .AND. CDSL.EQ.'SL') THEN
        IDGENG=NDGUXG
        IGPTOT=NGPTOTA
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
      IPERIOD=IDLSURWEST+IDLSUREAST
      IF (IPERIOD.NE.(NDLSUR-NDLON)) THEN
        CALL ABOR1(' SLCSET: IPERIOD AND NDLSUR ARE NOT CONSISTENT')
      ENDIF

      DO JGLLOC=NDGSAL-KSLWIDE,NDGENL+KSLWIDE
        KSLSTA(JGLLOC)=-999999999
        KSLONL(JGLLOC)=-999999999
        KSLOFF(JGLLOC)=-999999999
      ENDDO

      DO JGLGLO=NFRSTLAT(MYSETA),NLSTLAT(MYSETA)
        IGLLOC=MAX(-KSLWIDE,JGLGLO-NFRSTLOFF)
        IF (NONL(NPTRFLOFF+IGLLOC,MYSETB).GT.0) THEN
          ISS=NSTA(NPTRFLOFF+IGLLOC,MYSETB)
          IFF=ISS+NONL(NPTRFLOFF+IGLLOC,MYSETB)-1
          ZLSA(IGLLOC)=REAL(ISS-1)/REAL(NLOENG(JGLGLO))
          ZLFA(IGLLOC)=REAL(IFF-1)/REAL(NLOENG(JGLGLO))
        ENDIF
      ENDDO

      IPTSET=0

      ISLWM2=KSLWIDE-NDGSUR+1
      ZISLWM2=REAL(ISLWM2)

!OCL  NOPREEX
      IF (LELAM) THEN
        ZDIST=(MIN(EDELX,EDELY)*ZISLWM2)/RA
      ELSE
        ZDIST=(RPI*ZISLWM2)/(REAL(NDGLG)+0.5)
      ENDIF

      ILS = MAX(NDGSAG,MYFRSTACTLAT-KSLWIDE)-NFRSTLOFF
      ILF = MIN(IDGENG,MYLSTACTLAT +KSLWIDE)-NFRSTLOFF

!     Loop over my processors lats, -/+ KSLWIDE, but bound by NDGSAG,IDGENG.

      DO JGLLOC=ILS,ILF

        IALS=MAX(MYFRSTACTLAT,JGLLOC+NFRSTLOFF-KSLWIDE)-NFRSTLOFF
        IALF=MIN(MYLSTACTLAT ,JGLLOC+NFRSTLOFF+KSLWIDE)-NFRSTLOFF
        IF( IALS.LT.1 .OR. IALS.GT.NDGENL )THEN
          CALL ABOR1(' SLCSET: INVALID STARTING LOCAL LATITUDE IALS')
        ENDIF
        IF( IALF.LT.1 .OR. IALF.GT.NDGENL )THEN
          CALL ABOR1(' SLCSET: INVALID ENDING LOCAL LATITUDE IALF')
        ENDIF

        ZMINA=1.0
        ZMAXA=0.0

!       For DM-local latitude JGLLOC, loop -/+ KSLWIDE latitudes to find 
!       max and min angles for my core region.

        DO JGLLOC2=IALS,IALF
          IF (NONL(NPTRFLOFF+JGLLOC2,MYSETB).GT.0) THEN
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

          Z1GPMAX=1./REAL(NDLON)
          ZDLMAX=ZDIST

        ELSE

          IALSGLO = MAX(NDGSAG,JGLLOC+NFRSTLOFF-KSLWIDE)
          IALFGLO = MIN(IDGENG,JGLLOC+NFRSTLOFF+KSLWIDE)

          Z1GPMAX=0.0
          ZDLMAX=0.0

          DO JGLGLO2=IALSGLO,IALFGLO
            Z1GP=1./REAL(NLOENG(JGLGLO2))
            Z1GPMAX=MAX(Z1GPMAX,Z1GP)
            ZNUM=COS(ZDIST)-(RMU(JGLGLO2)*RMU(JGLGLO2))
            ZDEN=RSQM2(JGLGLO2)*RSQM2(JGLGLO2)
            ZRAP=MIN(1.,MAX(0., ZNUM/ZDEN ))
            ZDL=ACOS(ZRAP)/(2.*RPI)
            ZDLMAX=MAX(ZDLMAX,ZDL)
          ENDDO

        ENDIF

!       Add 1 grid point for west and east interpolation grid.

        ZANGLE=ZDLMAX+Z1GPMAX
        ZGPTS=ZANGLE*REAL(NLOENG(IALFGLO))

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

!       Rotate to other side if mimic lats (for ARPEGE only).

        IF( (.NOT.LELAM) .AND. (IGLGLO.LT.1 .OR. IGLGLO.GT.NDGLG) )THEN
          IF( IPTS.GT.NLOENG(IGLGLO)/2 )THEN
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
          LLCOND=IPTF-IPTS+1.GE.NLOENG(IGLGLO)
        ELSE
          LLCOND=IPTF-IPTS+1.GE.NLOENG(IGLGLO) .OR.
     &     (IGLGLO.LE.1+(KSLWIDE-1).OR.
     &     IGLGLO.LE.NDGLG-(KSLWIDE-1))
        ENDIF

        IF (LLCOND) THEN
          KSLSTA(JGLLOC)=1
          KSLONL(JGLLOC)=NLOENG(IGLGLO)
          KSLOFF(JGLLOC)=IPTSET+ISLPAD+1
          IPTSET=IPTSET+NLOENG(IGLGLO)+IPERIOD+ISLPAD*2
          ZANGLE=1.0
          ZGPTS=NLOENG(IGLGLO)
        ELSE
          KSLSTA(JGLLOC)=IPTS
          KSLONL(JGLLOC)=IPTF-IPTS+1
          KSLOFF(JGLLOC)=IPTSET+ISLPAD
          IPTSET=IPTSET+KSLONL(JGLLOC)+ISLPAD*2
        ENDIF

!       optional diagnostic output

        IF( LOUTPUT.AND.LMPDIAG )THEN
          WRITE(NULOUT,'(" SLCSET INFO: DM-LOCAL LAT=",I3,
     &      " N",A2,"STA=",I5,
     &      " N",A2,"ONL=",I5,
     &      " N",A2,"OFF=",I8,
     &      " ZDLMAX=",F10.5,
     &      " Z1GPMAX=",F10.5," ZANGLE=",F10.5," ZGPTS=",F10.5)')
     &      IGLGLO,
     &      CDSL,KSLSTA(JGLLOC),CDSL,KSLONL(JGLLOC),CDSL,KSLOFF(JGLLOC),
     &      ZDLMAX,Z1GPMAX,ZANGLE,ZGPTS
          CALL FLUSH(NULOUT)
        ENDIF

      ENDDO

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
          IF (IGPREM.EQ.0) THEN
            IGLLOC=IGLLOC+1
            IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)
            DO WHILE (IGPREM.LE.0)
              IGLLOC=IGLLOC+1
              IGPREM=NONL(NPTRFLOFF+IGLLOC,MYSETB)
            ENDDO
            IROFINC=IROFINC+IPERIOD
          ENDIF
          IGPREM=IGPREM-1
          IROFINC=KSLOFF(IGLLOC)+
     &            NONL(NPTRFLOFF+IGLLOC,MYSETB)-IGPREM-1+
     &            NSTA(NPTRFLOFF+IGLLOC,MYSETB)-KSLSTA(IGLLOC)-JROF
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

      DO JGLGLO=MAX(NDGSAG,NFRSTLAT(MYSETA)-KSLWIDE)
     &         ,MIN(IDGENG,NLSTLAT(MYSETA)+KSLWIDE)
        IGLLOC=JGLGLO-NFRSTLAT(MYSETA)+1
        DO JLON=1-NDLON,NDLON+NDLON
          ILON=JLON
          IF( (.NOT.LELAM).AND.(JGLGLO.LT.1 .OR. JGLGLO.GT.NDGLG) )THEN
            ILON=ILON+NLOENG(JGLGLO)/2
          ENDIF
          ILON=MOD(ILON-KSLSTA(IGLLOC)+NLOENG(JGLGLO),
     &     NLOENG(JGLGLO))+1
          IF (KSLSTA(IGLLOC).EQ.1.AND.
     &        KSLONL(IGLLOC).EQ.NLOENG(JGLGLO).AND.
     &        ILON.EQ.NLOENG(JGLGLO)) THEN
            ILON=0
          ENDIF
          KSLEXT(JLON,IGLLOC)=ILON
          IF (LOUTPUT.AND.LMPDIAG) THEN
            WRITE(NULOUT,'(
     &        " SLCSET: JLON,JGLGLO,IGLLOC,N",A2,"EXT(JLON,IGLLOC)=",
     &        4(2X,I6))') CDSL,JLON,JGLGLO,IGLLOC,KSLEXT(JLON,IGLLOC)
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
!     choice of '225' is empirical.
      IF(MOD(KASLB1,512).EQ.0) THEN
        KASLB1=KASLB1+225
      ELSE
        KASLB1=((KASLB1-1)/512 +1 ) * 512 +225
      ENDIF
      WRITE(NULOUT,'(" NA",A2,"B1 = ",I7)') CDSL,KASLB1

      IF (KSLWIDE.GT.0) THEN

        IF (NPROC.GT.1) THEN
          CALL SLRSET(CDSL,KSLWIDE,KASLB1,KSLRPTSUR,KSLSPTSUR,
     &     KSLSTA,KSLONL,KSLOFF,
     &     KSLPROCS,KSLMPBUFSZ,KSLRPT,KSLSPT,
     &     KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM)
!         Check that KASLB1 is big enough to contain communication data
          DO JROC=1,KSLPROCS
            IF(KSENDPTR(JROC+1)-KSENDPTR(JROC).GT.KASLB1) THEN
              WRITE(NULOUT,*) ' SLCSET: KASLB1 too small',
     &        KSENDPTR(JROC+1)-KSENDPTR(JROC),
     &        ' required, but the value is ',KASLB1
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

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SLCSET 
