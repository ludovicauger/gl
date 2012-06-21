      SUBROUTINE SCAN2MAD(CDCONF,KWORK,PSLBUF1,PSLBUF2,KBLOCKS,
     &                    KSLB2,KOBB1,POBBUF1)

!**** *SCAN2MAD* - Multi tasking interface to computations in grid-point space

!     Purpose. Multi tasking interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MAD(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KWORK  - size of work array for F.T.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
!                  FTINVH  - inverse Fourier tranform
!                  CPGAD   - non-lagged part of grid point computations
!                  CPG2AD  - non-lagged part of grid point computations (2D)
!                  CPGLGAD - lagged part of grid point computations
!                  CPG2LGAD- lagged part of grid point computations (2D)
!                  POS     - post-processing
!                  COBSAD  - non-lagged part of obs. computations
!                  COBSLGAD- lagged part of obs. computations
!                  FTDIRH  - direct Fourier transform
!                  QNEGHYP - confine humidity to physical quantity
!                  QNEGHYPAD - confine humidity to physical quantity adjoint

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-04-01
!        Bill Heckley and Mats Hamrud - 31:03:92 io schem
!        Drasko Vasiljevic and Mats Hamrud - 31:03:92 io schem
!        Laurent Labbe - 15:04:93 orography as control var. (SC2CGAP,CPG2AD)
!        Mats hamrud   - 93-11-19 (use only one Fourier file)
!        J.N.Thepaut - 94-05-18 Humidity control in var. job
!        Mats Hamrud - 94-11-02 New transform for Jb computaions
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        F.Bouttier 95-12-07 change COBSLAGAD interface
!        Modified 96-02-20 L. Isaksen  : Message passing option added
!        Modified 97-04-04 M. Janiskova : spectral transforms for rad.coef.
!        98-06-09 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!        Modified 97-12-18 E. Holm: Ozone included in Eulerian model
!                                   for data assimilation
!        Modified 98-03-04 C. Temperton : bugfix for adjoint of SWE
!        Modified 98-01-21 K. YESSAD : add dummy arguments to SLEXTPOLAD.
!        Modified 98-10-22 C. Temperton : adjoint of semi-Lagrangian SWE
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 98-10-27 G. Mozdzynski : load grid-point trajectory
!        Modified 99-01-26 C. Temperton : NTRSLTYPE=2
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFLEVG   ,
     &            NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,NGTC     ,
     &            NG2D5    ,NG3D5    ,NGT0     ,NGT1     ,LSPQ     ,
     &            NDGUN    ,NDGUX    ,LSPO3
      USE YOMCT0   , ONLY : NCONF    ,NMESSP   ,LMLTSK   ,
     &            LOBS     ,LMESSP   ,LRETC    ,LRUBC    ,LSLAG
      USE YOMCT1   , ONLY : LTRAJGP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMMUL   , ONLY : MLAT
      USE YOMJG    , ONLY : MAPMOCV
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSC2EV   ,NSC2EVO  ,
     &            NSLWIDE  ,NFLDSLB2 ,NFLDOBB1 ,NSLBR    ,NSLB1    ,
     &            NFLDSLB1 ,NSLB2
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,
     &            NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,
     &            GNORDM   ,OROG     ,OROGL    ,OROGM    ,GOMVRL   ,
     &            GOMVRM
      USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M
      USE YOMGT5B  , ONLY : GPTRAJ   ,NGPSTROW ,NGPENDROW
      USE YOMRINC  , ONLY : LNEGHYP
      USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,
     &            NPSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMTRSL  , ONLY : NTRSLTYPE

      IMPLICIT LOGICAL(L)


      CHARACTER*9 CDCONF
      REAL PSLBUF1(NPROMA,NFLDSLB1,NSLB1)
      REAL PSLBUF2(NPROMA,NFLDSLB2,KSLB2)
      REAL POBBUF1(NPROMA,NFLDOBB1,KOBB1)
      REAL ZOBBUF1(NASLB1,NFLDOBB1,NMESSP)
      CHARACTER*1 CLCONF
      REAL ZWORK(KWORK)
!     REAL ZQT5(NPROMA,NFLEVG)
!     REAL ZTT5(NPROMA,NFLEVG)
      REAL ZGT0(NPROMA,NGT0+NFGPUA,KBLOCKS)
      REAL ZGT1(NPROMA,NGT1+NFGPUA,KBLOCKS)
      REAL ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5,KBLOCKS)
      REAL ZGTC(NPROMA,NGTC,KBLOCKS)
      REAL ZPARITY(NFLDOBB1)

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------

!*       1.1 INITIAL SETUP

      IF(CDCONF(3:3).EQ.'B' .OR. CDCONF(3:3).EQ.'D')  THEN
        LLDERR=.FALSE.
      ELSE
        LLDERR=.TRUE.
      ENDIF
      IF(NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &   NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.
     &   NCONF/10.EQ.52.OR.NCONF/10.EQ.62.OR.
     &   NCONF/10.EQ.82) THEN
        LL2D=.TRUE.
      ELSE
        LL2D=.FALSE.
      ENDIF

! These indices may remain un-defined if corresponding fields
! are not allocated.
      IQT0=1
      IO3T0=1
      ILT0=1
      IIT0=1
      IAT0=1
      IQT1=1
      IO3T1=1
      ILT1=1
      IIT1=1
      IAT1=1
      IQT5=1
      IO3T5=1
      ILT5=1
      IIT5=1
      IAT5=1

!*       1.2   LOOP CONTROL
 121  CONTINUE

      LLALT0=.FALSE.
      IF(LMESSP) THEN
        IMLATLAG=1
      ELSE
        IMLATLAG=INCINT(MLAT,1)
      ENDIF

!!!! ------ extra stuff ------ !!!!

      IF (LL2D.AND.LSLAG) THEN
        IF(LMESSP) THEN
          IMLAT=1
        ELSEIF(CDCONF(6:6).NE.'0') THEN
          IF (CDCONF(6:6).EQ.'G' .OR.
     &     CDCONF(6:6).EQ.'W' .OR. CDCONF(6:6).EQ.'X') THEN
            IMLAT=IMLATLAG
          ELSEIF (CDCONF(6:6).EQ.'C' . OR. CDCONF(6:6).EQ.'V' .OR.
     &       CDCONF(6:6).EQ.'F') THEN
            IMLAT=IMLATLAG+NSLWIDE
          ELSE
            IMLAT=0
          ENDIF
        ELSEIF (CDCONF(5:5).EQ.'L') THEN
          IMLAT=IMLATLAG
        ELSE
          IMLAT=IMLATLAG+NSLWIDE
        ENDIF

!    -------------------------------------------------------------------
!*       0.    TRAJECTORY HANDLING.
!              --------------------

      IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
        IF(NSLBCT(3,IMLAT).EQ.1) THEN
          IF(CDCONF(4:4).NE.'0'.OR.
     &      (CDCONF(6:6).EQ.'V'.AND.LNEGHYP)) THEN

            IF(CDCONF(3:3).EQ.'A') THEN
              CLCONF='C'
            ELSE
              CLCONF='D'
            ENDIF
            IF (NTRSLTYPE.LE.1) THEN
              CALL FTINVH(CLCONF,IMLAT,LLDERR,LRETC,ZWORK,KWORK,ZGT5,
     &                 ZGTC,ISTROW,IENDROW,
     &                 NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,
     &                 KBLOCKS)
            ELSEIF (NTRSLTYPE.EQ.2) THEN
              ISTROW=MAX(1,NSLBCT(1,IMLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       4.1   NON-LAGGED PART OF COMPUTATIONS

      IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
        IF(NSLBCT(3,IMLAT).EQ.1) THEN
          IF(CDCONF(4:4).NE.'0')THEN

!*       4.2   POST EVENTS.

            IF(.NOT.LLALT0) THEN

              CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &         ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &         ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &         ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &         ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,INUL,IAT0
     &         ,IORT0,IORT0L,IORT0M
     &         ,IFLDSGT0,IFLDSFLT,LLDERR,LOROCTV,LRUBC,1,NFLEVG)

              ZGT0(:,:,:)=0.
            ENDIF
            IF(LMLTSK.AND.NSLWIDE.NE.0) THEN

              DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
                CALL EVWAIT(NSC2EV(JLAT))
              ENDDO
            ENDIF
            CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L
     &       ,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5
     &       ,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L
     &       ,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M
     &       ,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL
     &       ,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
            IF (LMESSP) THEN
              IOFFS=0
              IGPTOT=NGPTOT
            ELSE
              IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
              IGPTOT=NPROMA
            ENDIF
!           IF(LNEGHYP.AND..NOT.LL2D) THEN
!             CALL COPPZ(ISTROW,IENDROW,QT5,TT5,ZQT5,ZTT5)
!             CALL QNEGHYP(ISTROW,IENDROW,QT5,TT5,SPT5)
!           ENDIF
            DO JKGLO=1,IGPTOT,NPROMA
              ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=IOFFS+JKGLO
              CALL CPG25(CDCONF(4:4),ISTROW,IENDROW,IDUM,1
     &                 ,PSLBUF1,PSLBUF2
     &                 ,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)
     &                 ,GOMVRL(IOFF),GOMVRM(IOFF)
     &                 ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &                 ,ZGT5(1,IUT0,IBL)  ,ZGT5(1,IVT0,IBL)
     &                 ,ZGT5(1,IUT0L,IBL) ,ZGT5(1,IVT0L,IBL)
     &                 ,ZGT5(1,IDIVT0,IBL),ZGT5(1,IVORT0,IBL)
     &                 ,ZGT5(1,ISPT0,IBL) ,ZGT5(1,ISPT0L,IBL)
     &                 ,ZGT5(1,ISPT0M,IBL))
            ENDDO
          ENDIF
        ENDIF
      ENDIF

      ENDIF

!!!! ------ end of extra stuff ----- !!!!

      IF(LMESSP) THEN
        IMLAT=1
      ELSEIF(CDCONF(6:6).NE.'0') THEN
        IF (CDCONF(6:6).EQ.'G' .OR.
     &      CDCONF(6:6).EQ.'W' .OR. CDCONF(6:6).EQ.'X') THEN
          IMLAT=IMLATLAG
        ELSEIF (CDCONF(6:6).EQ.'C' . OR. CDCONF(6:6).EQ.'V' .OR.
     &          CDCONF(6:6).EQ.'F') THEN
          IMLAT=IMLATLAG-NSLWIDE
        ELSE
          IMLAT=0
        ENDIF
      ELSEIF (CDCONF(5:5).EQ.'L') THEN
        IMLAT=IMLATLAG
      ELSE
        IMLAT=IMLATLAG-NSLWIDE
      ENDIF

!    -------------------------------------------------------------------
!*       0.    TRAJECTORY HANDLING.
!              --------------------

      IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
        IF(NSLBCT(3,IMLAT).EQ.1) THEN
          IF(CDCONF(4:4).NE.'0'.OR.
     &      (CDCONF(6:6).EQ.'V'.AND.LNEGHYP)) THEN

            IF(CDCONF(3:3).EQ.'A') THEN
              CLCONF='C'
            ELSE
              CLCONF='D'
            ENDIF
            IF( LTRAJGP )THEN
              IF( NG3D0.NE.NG3D5 .OR. NG2D0.NE.NG2D5 )THEN
                WRITE(NULOUT,'("SCAN2MAD:FIELD NUMBER PROBLEM")')
                WRITE(NULOUT,'("SCAN2MAD:NG3D0,NG3D5=",2(2X,I6))')
     &            NG3D0,NG3D5
                WRITE(NULOUT,'("SCAN2MAD:NG2D0,NG2D5=",2(2X,I6))')
     &            NG2D0,NG2D5
                CALL ABOR1('SCAN2MAD:FIELD NUMBER PROBLEM')
              ENDIF
              IGPTRAJ=NG3D5*NFLEVG+NG2D5
              ZGT5(:,1:IGPTRAJ,:)=GPTRAJ(:,1:IGPTRAJ,:,NSTEP)
              ISTROW=NGPSTROW
              IENDROW=NGPENDROW
            ELSE
              CALL FTINVH(CLCONF,IMLAT,LLDERR,LRETC,ZWORK,KWORK,ZGT5,
     &                   ZGTC,ISTROW,IENDROW,
     &                   NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,
     &                   KBLOCKS)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       7.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA
!              ----------------------------------------------------

      IF(CDCONF(7:7).NE.'0')THEN
        IF(IMLATLAG.GE.NDGSA.AND.IMLATLAG.LE.NSLBR) THEN
          IF(NSLBCT(4,IMLATLAG).EQ.1) THEN
            IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
            CALL FTDIRHAD(CDCONF,IMLATLAG,ISTROWL,IENDROWL,
     &                    IFLDSGT1,KBLOCKS,ZWORK,KWORK,ZGT1)
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       6.    GRID POINT CALCULATIONS FOR ANALYSIS
!              ------------------------------------

      IGT1     = 1
      IUT1     = IGT1
      IVT1     = IUT1 +NFLEVG
      ISPT1    = IVT1 +NFLEVG
      ITT1     = ISPT1+1
      IPTX     = ITT1
      IF( LSPQ ) THEN
        IQT1   = IPTX +NFLEVG
        IPTX   = IQT1
      ENDIF
      IF( LSPO3 ) THEN
        IO3T1  = IPTX +NFLEVG
        IPTX   = IO3T1
      ENDIF
      ISVT1    = IPTX +NFLEVG
      IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

      IF(CDCONF(6:6).NE.'0')THEN

!*       6.0   COMPUTE ADRESSES

        IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
          IF(NSLBCT(3,IMLAT).EQ.1) THEN
            ISTROW=MAX(1,NSLBCT(1,IMLAT))
            IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
            CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &       ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &       ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &       ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &       ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IAT0,INUL,INUL
     &       ,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

            ZGT0(:,:,:)=0.
            LLALT0=.TRUE.
          ENDIF
        ENDIF

!*       6.1   COMPARISON WITH OBSERVATIONS.

        IF(CDCONF(6:6).EQ.'V' .OR. CDCONF(6:6).EQ.'F') THEN
          IF(IMLATLAG.GE.NDGSA.AND.IMLATLAG.LE.NSLBR) THEN
            IF(NSLBCT(4,IMLATLAG).EQ.1) THEN
              ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))

!*       6.1.1 LAGGED PART OF GRIDPOINT COMPUTATIONS.

              IF(LOBS)         THEN
               IF (IENDROWL.GE.NDGUN.AND.ISTROWL.LE.NDGUX) THEN
                IF (LMESSP) THEN
                  ZOBBUF1(:,:,:) = 0.0
                  CALL COBSLAGAD(ISTROWL,IENDROWL
     &                          ,NASLB1,.FALSE.,NMESSP,ZOBBUF1)
                ELSE
                  CALL COBSLAGAD(ISTROWL,IENDROWL
     &                          ,NPROMA,.FALSE.,KOBB1,POBBUF1)
                ENDIF
               ENDIF
              ENDIF

!*       6.1.2 LAGGED PART, WAIT EVENTS.

              IF(LMLTSK.AND.NSLWIDE.NE.0) THEN
                DO JLAT=MAX(1,ISTROWL),MIN(NDGL,IENDROWL)
                  CALL EVPOST(NSC2EVO(JLAT))
                ENDDO
              ENDIF
              IF (LMESSP.AND.LOBS) THEN
                ZPARITY(1:2*NFLEVG) = -1
                ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
                CALL SLEXTPOLAD(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,
     &           NFLDOBB1,ZOBBUF1,ZPARITY)
! COMMUNICATION NOT NEEDED ??
                CALL SLADD3PAD(NFLDOBB1,POBBUF1,ZOBBUF1)

              ENDIF
            ENDIF
          ENDIF
          CALL GSTATS(35,0)
!*       6.1.3 NON-LAGGED PART OF COMPUTATIONS

          IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
            IF(NSLBCT(3,IMLAT).EQ.1) THEN
              IF(LMLTSK.AND.NSLWIDE.NE.0) THEN

                DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
                  CALL EVWAIT(NSC2EVO(JLAT))
                ENDDO
              ENDIF
              IF(LOBS) THEN
                IF (LMESSP) THEN
                  IOFFS=0
                  IGPTOT=NGPTOT
                ELSE
                  IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
                  IGPTOT=NPROMA
                ENDIF
                IF (IENDROW.GE.NDGUN.AND.ISTROW.LE.NDGUX) THEN
                 DO JKGLO=1,IGPTOT,NPROMA
                  ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
                  IBL=(JKGLO-1)/NPROMA+1
                  IOFF=IOFFS+JKGLO
                  CALL COBSAD(ISTROW,IENDROW,1,ICEND,JKGLO,KOBB1,POBBUF1
     &                       ,GM(IOFF)
     &                       ,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL)
     &                       ,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)
     &                       ,ZGT0(1,IO3T0,IBL),ZGT0(1,ISPT0,IBL)
     &                       ,ZGT0(1,ILT0,IBL),ZGT0(1,IIT0,IBL)
     &                       ,ZGT0(1,IAT0,IBL))
                  IF(LNEGHYP) THEN
                    CALL QNEGHYPAD(ISTROW,IENDROW,1,ICEND
     &                            ,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)
     &                            ,ZGT0(1,ISPT0,IBL)
     &                            ,ZGT5(1,IQT5,IBL),ZGT5(1,ITT5,IBL)
     &                            ,ZGT5(1,ISPT5,IBL))
                  ENDIF
                 ENDDO
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF

!*       6.2   GRID PONT CALCULATIONS FOR JG

        IF (CDCONF(6:6).EQ.'G' .OR.
     &      CDCONF(6:6).EQ.'W' .OR. CDCONF(6:6).EQ.'X') THEN
          CALL GSTATS(35,0)

          IF(IMLATLAG.GE.NDGSA.AND.IMLATLAG.LE.NSLBR) THEN
            IF(NSLBCT(4,IMLATLAG).EQ.1) THEN
              ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))

              IVORT1   = 1
              IDIVT1   = IVORT1+NFLEVG
              ISPT1    = IDIVT1+NFLEVG
              ITT1     = ISPT1 +1
              IPTX     = ITT1
              IF( LSPQ ) THEN
                IQT1   = IPTX  +NFLEVG
                IPTX   = IQT1
              ENDIF
              IF( LSPO3 ) THEN
                IO3T1  = IPTX  +NFLEVG
                IPTX   = IO3T1
              ENDIF
              ISVT1    = IPTX  +NFLEVG
              IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
              IF (LMESSP) THEN
                IOFFS=0
                IGPTOT=NGPTOT
              ELSE
                IOFFS=NSTAGP(NSLBCT(1,IMLATLAG))-1
                IGPTOT=NPROMA
              ENDIF
              DO JKGLO=1,IGPTOT,NPROMA
                ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
                IBL=(JKGLO-1)/NPROMA+1
                IOFF=IOFFS+JKGLO
                IF (CDCONF(6:6).EQ.'G' .OR. CDCONF(6:6).EQ.'W') THEN
                  CALL JGNRAD (CDCONF(6:6),ISTROWL,IENDROWL,ICEND,JKGLO
     &                        ,GEMU(IOFF),MAPMOCV(IOFF)
     &                        ,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)
     &                        ,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)
     &                        ,ZGT0(1,IO3T0,IBL),ZGT0(1,ISVT0,IBL)
     &                        ,ZGT0(1,ISPT0,IBL)
     &                        ,ZGT1(1,IVORT1,IBL),ZGT1(1,IDIVT1,IBL)
     &                        ,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)
     &                        ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)
     &                        ,ZGT1(1,ISPT1,IBL))
                ELSE
                  CALL JGNRIAD (ISTROWL,IENDROWL,ICEND,JKGLO
     &                         ,GEMU(IOFF),MAPMOCV(IOFF)
     &                         ,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)
     &                         ,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)
     &                         ,ZGT0(1,IO3T0,IBL),ZGT0(1,ISVT0,IBL)
     &                         ,ZGT0(1,ISPT0,IBL)
     &                         ,ZGT1(1,IVORT1,IBL),ZGT1(1,IDIVT1,IBL)
     &                         ,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)
     &                         ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)
     &                         ,ZGT1(1,ISPT1,IBL))
                ENDIF
              ENDDO

            ENDIF
          ENDIF
        ENDIF
      ELSE
        CALL GSTATS(35,0)
      ENDIF

!    -------------------------------------------------------------------
!*       5.    POST-PROCESSING and norm localization
!              -------------------------------------

      IF(CDCONF(5:5).EQ.'L')THEN
        IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
          IF(NSLBCT(4,IMLAT).EQ.1) THEN
            ISTROW=MAX(1,NSLBCT(1,IMLAT))
            IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))

            CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &       ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &       ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &       ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &       ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IAT0,INUL,INUL
     &       ,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

            ZGT0(:,:,:)=0.

            IF (LMESSP) THEN
              IOFFS=0
              IGPTOT=NGPTOT
              ICSTA=1
            ELSE
              IOFFS=NSTAGP(ISTROWL)-1
              IGPTOT=NSTABUF(IENDROWL)+NLOENG(IENDROWL)+2-
     &               NSTABUF(ISTROWL)+1
              ICSTA=NSTABUF(ISTROWL)
            ENDIF
            DO JKGLO=1,IGPTOT,NPROMA
              ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=IOFFS+JKGLO
              CALL LCNORGGAD (ICSTA,ICEND
     &         ,GELAM(IOFF),GELAT(IOFF),GM(IOFF)
     &         ,ZGT0(1,IUT0,IBL) ,ZGT0(1,IVT0,IBL) ,ZGT0(1,ITT0,IBL)
     &         ,ZGT0(1,IQT0,IBL) ,ZGT0(1,ISPT0,IBL)
     &         ,ZGT1(1,IUT1,IBL) ,ZGT1(1,IVT1,IBL) ,ZGT1(1,ITT1,IBL)
     &         ,ZGT1(1,IQT1,IBL) ,ZGT1(1,ISPT1,IBL))
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       4.    GRIDPOINT COMPUTATIONS.
!              ----------------------

      IF(CDCONF(4:4).NE.'0')THEN
        IF(IMLATLAG.GE.NDGSA.AND.IMLATLAG.LE.NSLBR) THEN
          IF(NSLBCT(4,IMLATLAG).EQ.1) THEN

!*       4.4   LAGGED PART OF GRIDPOINT COMPUTATIONS.

            IF (LMESSP) THEN
              IOFFS=0
              IGPTOT=NGPTOT
            ELSE
              IOFFS=NSTAGP(NSLBCT(1,IMLATLAG))-1
              IGPTOT=NPROMA
            ENDIF
            DO JKGLO=1,IGPTOT,NPROMA
              ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=IOFFS+JKGLO
              IF(.NOT.LL2D) THEN
                CALL CPGLAGAD(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO
     &           ,PSLBUF2
     &           ,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)
     &           ,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)
     &           ,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)
     &           ,ZGT1(1,IUT1,IBL) ,ZGT1(1,IVT1,IBL) ,ZGT1(1,ITT1,IBL)
     &           ,ZGT1(1,IQT1,IBL) ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)
     &           ,ZGT1(1,ISPT1,IBL))
              ELSE
                CALL CPG2LGAD(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO
     &                       ,NSLB1,NSLB2,PSLBUF1,PSLBUF2,GM(IOFF)
     &                       ,GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)
     &                       ,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)
     &                       ,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)
     &                       ,RINDX(IOFF),RINDY(IOFF)
     &                       ,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)
     &                       ,ZGT1(1,ISPT1,IBL))
              ENDIF
            ENDDO

!*       4.3   LAGGED PART WAIT EVENTS.

            IF(LMLTSK.AND.NSLWIDE.NE.0) THEN
              DO JLAT=MAX(1,ISTROWL),MIN(NDGL,IENDROWL)
                CALL EVPOST(NSC2EV(JLAT))
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       4.1   NON-LAGGED PART OF COMPUTATIONS

      IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
        IF(NSLBCT(3,IMLAT).EQ.1) THEN
          IF(CDCONF(4:4).NE.'0')THEN

!*       4.2   POST EVENTS.

            IF(.NOT.LLALT0) THEN

              CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &         ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &         ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &         ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &         ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,INUL,IAT0
     &         ,IORT0,IORT0L,IORT0M
     &         ,IFLDSGT0,IFLDSFLT,LLDERR,LOROCTV,LRUBC,1,NFLEVG)

              ZGT0(:,:,:)=0.
            ENDIF  
            IF(LMLTSK.AND.NSLWIDE.NE.0) THEN

              DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
                CALL EVWAIT(NSC2EV(JLAT))
              ENDDO
            ENDIF
            CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L
     &       ,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5
     &       ,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L
     &       ,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M
     &       ,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL
     &       ,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

            IF (LRETC) THEN
              CALL SC2CGAPTC(IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N
     &         ,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C
     &         ,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N
     &         ,ICOR,IAC
     &         ,IFLDSGTC)
            ENDIF

            IF (LMESSP) THEN
              IOFFS=0
              IGPTOT=NGPTOT
            ELSE
              IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
              IGPTOT=NPROMA
            ENDIF
!           IF(LNEGHYP.AND..NOT.LL2D) THEN
!             CALL COPPZ(ISTROW,IENDROW,QT5,TT5,ZQT5,ZTT5)
!             CALL QNEGHYP(ISTROW,IENDROW,QT5,TT5,SPT5)
!           ENDIF
            DO JKGLO=1,IGPTOT,NPROMA
              ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=IOFFS+JKGLO
              IF(.NOT.LL2D) THEN
                CALL CPGAD(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO
     &           ,PSLBUF2,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)
     &           ,RATATH(IOFF),RATATX(IOFF)
     &           ,OROG(IOFF)
     &           ,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL),ZGT0(1,IUT0,IBL)
     &           ,ZGT0(1,IVT0,IBL)  ,ZGT0(1,ITT0,IBL)  ,ZGT0(1,IQT0,IBL)  
     &           ,ZGT0(1,IO3T0,IBL) ,ZGT0(1,ISVT0,IBL),ZGT0(1,ISPT0,IBL)
     &           ,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL),ZGT0(1,ITT0L,IBL)
     &           ,ZGT0(1,IQT0L,IBL) ,ZGT0(1,IO3T0L,IBL)
     &           ,ZGT0(1,ISVT0L,IBL),ZGT0(1,ISPT0L,IBL)
     &           ,ZGT0(1,ITT0M,IBL),ZGT0(1,IQT0M,IBL),ZGT0(1,IO3T0M,IBL)
     &           ,ZGT0(1,ISVT0M,IBL),ZGT0(1,ISPT0M,IBL)
     &           ,ZGT5(1,IVORT5,IBL),ZGT5(1,IDIVT5,IBL),ZGT5(1,IUT5,IBL)
     &           ,ZGT5(1,IVT5,IBL)  ,ZGT5(1,ITT5,IBL)  ,ZGT5(1,IQT5,IBL)
     &           ,ZGT5(1,IO3T5,IBL) ,ZGT5(1,ISVT5,IBL),ZGT5(1,ISPT5,IBL)
     &           ,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL),ZGT5(1,ITT5L,IBL)
     &           ,ZGT5(1,IQT5L,IBL) ,ZGT5(1,IO3T5L,IBL)
     &           ,ZGT5(1,ISVT5L,IBL),ZGT5(1,ISPT5L,IBL)
     &           ,ZGT5(1,ITT5M,IBL),ZGT5(1,IQT5M,IBL),ZGT5(1,IO3T5M,IBL)
     &           ,ZGT5(1,ISVT5M,IBL),ZGT5(1,ISPT5M,IBL)
     &           ,ZGTC(1,IRAB3C,IBL),ZGTC(1,IRAB4C,IBL)
     &           ,ZGTC(1,IRAB6C,IBL),ZGTC(1,IRAB3N,IBL)
     &           ,ZGTC(1,IRAB4N,IBL),ZGTC(1,IRAB6N,IBL)
     &           ,ZGTC(1,IRAT1C,IBL),ZGTC(1,IRAT2C,IBL)
     &           ,ZGTC(1,IRAT3C,IBL),ZGTC(1,IRAT4C,IBL)
     &           ,ZGTC(1,IRAT5C,IBL),ZGTC(1,IRAT1N,IBL)
     &           ,ZGTC(1,IRAT2N,IBL),ZGTC(1,IRAT3N,IBL)
     &           ,ZGTC(1,IRAT4N,IBL),ZGTC(1,IRAT5N,IBL)
     &           ,ZGTC(1,ICOR,IBL),ZGTC(1,IAC,IBL))
              ELSE
                CALL CPG2AD(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO
     &           ,PSLBUF1,PSLBUF2
     &           ,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)
     &           ,OROG5(IOFF),OROG5L(IOFF),OROG5M(IOFF)
     &           ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &           ,ZGT0(1,IUT0,IBL) ,ZGT0(1,IVT0,IBL)
     &           ,ZGT0(1,IUT0L,IBL),ZGT0(1,IVT0L,IBL),ZGT0(1,IDIVT0,IBL)
     &           ,ZGT0(1,IVORT0,IBL),ZGT0(1,ISPT0,IBL)
     &           ,ZGT0(1,ISPT0L,IBL),ZGT0(1,ISPT0M,IBL)
     &           ,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)
     &           ,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)
     &           ,ZGT5(1,IDIVT5,IBL),ZGT5(1,IVORT5,IBL)
     &           ,ZGT5(1,ISPT5,IBL) ,ZGT5(1,ISPT5L,IBL)
     &           ,ZGT5(1,ISPT5M,IBL))
              ENDIF
            ENDDO
!           IF(LNEGHYP.AND..NOT.LL2D) THEN
!             CALL COPPZ(ISTROW,IENDROW,ZQT5,ZTT5,QT5,TT5)
!             CALL QNEGHYPAD(ISTROW,IENDROW,QT0,TT0,SPT0
!    S                       ,QT5,TT5,SPT5)
!           ENDIF
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       3.   FOURIER SPACE COMPUTATIONS :
!             INVERSE FOURIER TRANSFORM, READ IN FOURIER DATA.
!             ------------------------------------------------

      CALL GSTATS(35,1)
      IF(CDCONF(3:3).NE.'0')THEN
        IF(IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
          IF(NSLBCT(3,IMLAT).EQ.1) THEN
            CALL FTINVHAD(CDCONF(3:3),LLDERR,LOROCTV,ISTROW,
     &                    IENDROW,KBLOCKS,ZWORK,KWORK,ZGT0)
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       9.    LOOP CONTROL
!              ------------

      IF(.NOT.LMESSP.AND.IMLAT.LT.NSLBR) GO TO 121

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE SCAN2MAD
