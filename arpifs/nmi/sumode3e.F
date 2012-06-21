      SUBROUTINE SUMODE3E(KVIMOD)


      USE YOMCT0   , ONLY : NCONF    ,LIOHOU
      USE YOMDIM   , ONLY : NXMAX    ,NXPEC    ,NXPECG
      USE YOMDYN   , ONLY : SIVP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMNMIA  , ONLY : LTRANS   ,LNMIPR   ,LNMIFF
      USE YOMNMIB  , ONLY : FREQ     ,FREQ2
      USE YOMGEM   , ONLY : RSTRET   ,RCOR0    ,RCOR1
      USE YOMCST   , ONLY : ROMEGA   ,RA       ,RG
      USE YOMIOS   , ONLY : NIOSPH   ,NBLIOSH  ,NIOBFSH  ,NIOHOU   ,
     &            NBLIOHO  ,NIOBFHO
      USE YOMSPHB  , ONLY : SPHBUF   ,NSTASPHB
      USE YOMHOUB  , ONLY : HOUBUF   ,NSTAHOUB
      USE YOMMP    , ONLY : MYSETA   ,NPROCM

#ifdef DOC

!**** *SUMODE3E* - COMPUTE NORMAL MODES FOR MULTI-LEVEL MODEL
!*                 CALLED IN CASE MATRICES AND FREQUENCIES MUST BE COMPUTED
!*


!     PURPOSE. - TO COMPUTE THE NORMAL MODES FOR A STRETCHED CO-
!     --------   ORDINATE MULTI-LEVEL MODEL ON THE SPHERE.
!              - STORING OF MATRICES OF FREQUENCIES        (EXPLICIT MODES)
!              - STORING OF "LTYPGR,LTYPDB,LTYPTD" ARRAYS  (EXPLICIT MODES)
!              - STORING OF HELP ARRAYS                    (IMPLICIT MODES)

!**   INTERFACE.
!     ----------
!        *CALL* *SUMODE3E(KVIMOD)*

!        EXPLICIT ARGUMENTS
!        ------------------
!                          KVIMOD : Number if vertical modes to be catered for.

!        IMPLICIT ARGUMENTS :  in YOMNMI : LTYPGR,... ; FREQ, ...
!        --------------------  in YOMDYN : (SIVP(JK),JK=1,KVIMOD)
!                              in YOMLAP : NACNO(JN),...
!                              in YOMGEM : RSTRET
!                              in YOMLUN : NSPHMO,NHOUMO,NPINMI,NFREQ2,NLTYPE
!                              in YOMCST : ROMEGA,RA,RPI
!                              in YOMGC  : RCOR0,RCOR1
!                                       RCOR0  - EXPANSION OF CORIOLIS PARAMETER
!                                       RCOR1  - EXPANSION OF CORIOLIS PARAMETER
!                        f = 2 * ROMEGA * [ RCOR0 + (SQRT(3) * RCOR1)  * RMU ]

!     METHOD.  SEE DOCUMENTATION.
!     -------

!     EXTERNALS.   SCINIM - SET UP MATRIX FOR SOLVING LIN. EQ.
!     ----------   EIGSOL - OBTAIN EIGENVALUES AND EIGENVECTORS
!                  SCORDO - ORDER FREQUENCIES AND MODES
!                  SCNORM - NORMALIZE MODES
!                  SGECO  - FACTOR A MATRIX BY GAUSSIAN ELIMINATION
!                  SGEDI  - OBTAIN INVERSE OF MATRIX
!                  MIOBUFR  | MIO subroutines
!                  MIOSREC  | for writing
!                  MIOGETFB | on normal modes (NIOSPH,NIOHOU)
!                  MIOWRITE | or help arrays(NIOPIN) files

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!      P.COURTIER AND J.F. GELEYN: A GLOBAL MODEL WITH VARAIBLE
!      RESOLUTION. APPLICATION TO A SHALLOW-WATER MODEL.
!      QUA.J.ROI.MET.SOC. 1988.

!     AUTHOR.
!     -------
!        LARS ISAKSEN *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-05-05 (Split off from old SUMODE3)
!     ---------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL ZA(3*(NXMAX+1)*3*(NXMAX+1)),ZEPS(0:NXMAX)
      REAL ZD(0:NXMAX+1),ZK(0:NXMAX),ZP(0:NXMAX),ZQ(0:NXMAX)
      REAL ZSCR(6*NXMAX+6), ZDETA(2)
      REAL ZWSPH(((3*(NXMAX+1)*3*(NXMAX+1)-1)/512+1)*512,1)
      REAL ZWHOU(((3*(NXMAX+1)*3*(NXMAX+1)-1)/512+1)*512,1)
      REAL ZFREQR(3*(NXMAX+1)),ZFREQI(3*(NXMAX+1)),ZRWOR(3*(NXMAX+1))
      REAL ZZFREQ(KVIMOD,3*NXPEC)
      INTEGER IWOR(3*(NXMAX+1))

!     ------------------------------------------------------------------

!*    1.1   PREAMBLE

      IFREQ = 6*NXPEC
      IFREQG = 6*NXPECG
      ZRA2 = RA**2
      ZOM2 = ROMEGA*2
      IFLAG = 1

      IF(LIOHOU) THEN
        IMAXRECS=KVIMOD*(NXMAX+1)
        CALL MIOBUFR(NIOSPH,NIOBFSH,ZWSPH,ZWSPH,NBLIOSH)
        CALL MIOSREC(NIOSPH,0,0,IMAXRECS,0,0)
        CALL MIOBUFR(NIOHOU,NIOBFHO,ZWHOU,ZWHOU,NBLIOHO)
        CALL MIOSREC(NIOHOU,0,0,IMAXRECS,0,0)
      ENDIF

!*    1.2   COMPUTE MAPPING FACTOR AND CORIOLIS EXPANSIONS.
!           For c=1 and if NSTTYP=1 : RCOR0=0 and RCOR1*SQRT(3)=1

      IF (LTRANS) THEN
        ZCP1SC = RSTRET+1./RSTRET
        ZCM1SC = RSTRET-1./RSTRET
        ZFP0 = ZCP1SC*ZCP1SC/4.
        ZFP1 = ZCP1SC*ZCM1SC/2.
        ZFP2 = ZCM1SC*ZCM1SC/4.
        ZF0  = RCOR0
        ZF1  = RCOR1*SQRT(3.)
      ELSE
        ZFP0 = 1.
        ZFP1 = 0.
        ZFP2 = 0.
        ZF0  = 0.
        ZF1  = 1.
      ENDIF

!     **************************************************
!     *** BEGINNING OF LOOP OVER JK (VERTICAL MODES) ***
!     ***                                            ***

      MODES_LOOP: DO JK=1,KVIMOD

        ICFRQ =0
        ICFREQ=0

!       *********************************************
!       *** BEGINNING OF LOOP OVER WAVE NUMBERS M ***
!       ***                                       ***

        WAVE_LOOP: DO JM=0,NXMAX
          IF (MYSETA.NE.NPROCM(JM)) CYCLE
          IREC=(JK-1)*(NXMAX+1)+JM+1
          IF(LIOHOU) THEN
            IBUFSH=MIOGETFB(NIOSPH,IREC)
            IBUFHO=MIOGETFB(NIOHOU,IREC)
          ELSE
            IBUFSH=1
            IBUFHO=1
          ENDIF

!*        2.1   COMPUTE HELP ARRAYS FOR EXPLICIT NMI

          DO JN=MAX(JM,1),NXMAX
            ZEPS(JN) = SQRT(REAL(JN*(JN+1))*SIVP(JK)*ZFP0)/(ZOM2*RA)
            ZD(JN)   = SQRT(REAL(JN**2-JM**2)/REAL(4*JN**2-1))
            ZK(JN)   = - REAL(JM)/REAL(JN*(JN+1))
            ZP(JN)   = ZD(JN)*REAL(JN+1)/REAL(JN)
            ZQ(JN)   = SQRT(REAL((JN+1)**2-JM**2)/
     &                 REAL(4*(JN+1)**2-1))*REAL(JN)/REAL(JN+1)
          ENDDO
          IN=NXMAX+1
          ZD(IN) = SQRT(REAL(IN*IN-JM*JM)/REAL(4*IN*IN-1))

          IJMAX=  MAX(JM,1)-1
          ZEPS(0:IJMAX) = 0.
          ZP(0:IJMAX)   = 0.
          ZK(0:IJMAX)   = 0.
          ZQ(0:IJMAX)   = 0.
          ZD(0:IJMAX)   = 0.

          IF(JM.EQ.0) THEN
            ZP(1) = 0.
          ENDIF

!         ------------------------------------------------------------

!*        3.    COMPUTE THE MATRIX DESCRIBING LINEARISED EQ. (ZA)
!               -------------------------------------------------


          ZA(1:3*(NXMAX+1)*3*(NXMAX+1))=0.

          CALL SCINIM(NXMAX,JM,ZA,ZD,ZK,ZP,ZQ,ZEPS,ZF0,ZF1,ZFP0,ZFP1,
     &                ZFP2)

!         ------------------------------------------------------------

!*        4.    SOLVE EIGEN-VALUE PROBLEM.
!               --------------------------

          IORDR=3*(NXMAX+1-JM)

!*        4.1   COMPUTE EIGENVALUES (ZFREQx) AND EIGENVECTORS (ZWHOU) OF "ZA".

          IERR=0
          CALL EIGSOL(IORDR,IORDR,ZA,ZFREQR,ZFREQI,1,ZWHOU(1,IBUFHO),
     &                IWOR,ZRWOR,IERR)
          IF(IERR.NE.0)THEN
            WRITE(NULOUT,'('' ERROR IN RG : IERR ='',I8)')IERR
            IFLAG=0
            CALL ABOR1('SUMODE3 : ERROR IN RG (EIGSOL) CALL')
          ENDIF

!*        4.2   ORDER AND NORMALIZE THE MODES.

          CALL SCORDO(IORDR,ZFREQR,ZFREQI,ZWHOU(1,IBUFHO),
     &                ZWSPH(1,IBUFSH))
          CALL SCNORM(JM,NXMAX,IORDR,ZWHOU(1,IBUFHO),ZOM2,SIVP(JK))

!*        4.3   FIX SIGNS OF EIGENVECTORS

!         FIRST WESTWARD GRAVITY MODES :
!              "DIAGONAL DIVERGENCE COMPONENT" SET POSITIVE
!         THEN  ROSSBY MODES :
!              "DIAGONAL VORTICITY COMPONENT" SET POSITIVE
!         THEN  EASTWARD GRAVITY MODES :
!              "DIAGONAL DIVERGENCE COMPONENT" SET POSITIVE

!         ROW = 1 : VORTICITY    I
!         ROW = 2 : DIVERGENCE   I  NORMALIZED AS IN COURTIER-GELEYN
!         ROW = 3 : GEOPOTENTIAL I

!         EX.:
!            . . .  . . *  . . .   VOR N=M
!            . . *  . . .  * . .   DIV N=M
!        I   . . .  . . .  . . .   PHI N=M
!        O   . . .  . * .  . . .   VOR N=M+1
!        R   . * .  . . .  . * .   DIV N=M+1           * SET POSITIVE
!        D   . . .  . . .  . . .   PHI N=M+1
!        R   . . .  * . .  . . .   VOR N=M+2=NXMAX
!            * . .  . . .  . . *   DIV N=M+2=NXMAX
!            . . .  . . .  . . .   PHI N=M+2=NXMAX
!            INGW  INRO  INGE

!         CAUTION : DEGENERATE CASE FOR M=0
!         EXTRA CAUTION : VARIATIONAL CONFS. RELY ON 1/3,1/3,1/3
!                         DIVISION, DO NOT CHANGE WITHOUT CONSULTING
!                         SCIENTISTS IN CHARGE OF JB FORMULATION

          ICONF=NCONF/100
          IF(ICONF.NE.1) THEN
            IF (JM.EQ.0.AND..NOT.LNMIFF) THEN
              INGW = NXMAX
              INRO = NXMAX+3
              INGE = NXMAX
            ELSEIF (JM.EQ.0.AND.LNMIFF) THEN
              INGW = NXMAX-1
              INRO = NXMAX+3
              INGE = NXMAX+1
            ELSE
              INGW = IORDR/3
              INRO = INGW
              INGE = INGW
            ENDIF
          ELSE   
            INGW = IORDR/3
            INRO = INGW
            INGE = INGW
          ENDIF  

          IROW = 2
          DO JCOL = 1,INGW
            IDEB = (JCOL-1)*IORDR
            IDIA = IORDR + IROW - 3*JCOL
            IF ( ZWHOU(IDEB+IDIA,IBUFHO).LT.0.0 ) THEN
              DO JJ = 1,IORDR
                ZWHOU(IDEB+JJ,IBUFHO) = -ZWHOU(IDEB+JJ,IBUFHO)
              ENDDO
            ENDIF
          ENDDO

          IROW = 1
          DO JCOL = 1,INRO
            IDEB = (INGW+JCOL-1)*IORDR
            IDIA = IORDR + IROW - 3*JCOL
            IF ( ZWHOU(IDEB+IDIA,IBUFHO).LT.0.0 ) THEN
              DO JJ = 1,IORDR
                ZWHOU(IDEB+JJ,IBUFHO) = -ZWHOU(IDEB+JJ,IBUFHO)
              ENDDO
            ENDIF
          ENDDO

          IROW = 2
          DO JCOL = 1,INGE
            IDEB = (INGW+INRO+JCOL-1)*IORDR
            IDIA = IROW + 3*(JCOL-1)
            IF ( ZWHOU(IDEB+IDIA,IBUFHO).LT.0.0 ) THEN
              DO JJ = 1,IORDR
                ZWHOU(IDEB+JJ,IBUFHO) = -ZWHOU(IDEB+JJ,IBUFHO)
              ENDDO
            ENDIF
          ENDDO

!*        4.4   PRINT SOME FREQUENCIES

          IF (LNMIPR) THEN
            WRITE(NULOUT,441)
            WRITE(NULOUT,442) JM
            WRITE(NULOUT,'('' REAL PART OF FREQUENCIES'')')
            WRITE(NULOUT,'(14(1X,E8.2))')(ZFREQR(J),J=1,IORDR)
            ZTES=ZFREQI(ISAMAX(IORDR,ZFREQI,1))
            IF(ZTES.NE.0.)THEN
              WRITE(NULOUT,'('' IMAGINARY PART OF FREQUENCIES'')')
              WRITE(NULOUT,'(14(1X,E8.2))')(ZFREQI(J),J=1,IORDR)
            ENDIF
          ENDIF

          IF (JM.LE.10.AND.LNMIPR) THEN
            IPRGW = 10
            IPRGE = 10
            IPRR  = 10
            IF (INGW.LT.IPRGW) IPRGW = INGW
            IF (INGE.LT.IPRGE) IPRGE = INGE
            IF (INRO.LT.IPRR ) IPRR  = INRO

            WRITE(NULOUT,444) SIVP(JK)
            WRITE(NULOUT,445)

!           WESTWARD GRAVITY :

            WRITE(NULOUT,446) (ZFREQR(INGW     +1-J),J=1,IPRGW)

!           EASTWARD GRAVITY   (The first one is the Kelvin mode) :

            WRITE(NULOUT,447) (ZFREQR(INGW+INRO+ J ),J=1,IPRGE)

!           ROSSBY (The first one is the mixed Rossby/grav. mode) :

            WRITE(NULOUT,448) (ZFREQR(INGW     + J ),J=1,IPRR)

          ENDIF

 441      FORMAT(' ')
 442      FORMAT(' FREQUENCIES/(2*OMEGA) FOR ZONAL WAVENUMBER',I3)
 444      FORMAT(' PHIBAR=',G13.5,' (M/SEC)**2')
 445      FORMAT(' FIRST MERIDIONAL (l=n-m) MODES.',
     &          ' KELVIN: the first eastward component ;',
     &          ' MIXED ROSSBY-GRAVITY : the first Rossby component. ' )
 446      FORMAT(' W. GRAV. : ',10G12.4)
 447      FORMAT(' E. GRAV. : ',10G12.4)
 448      FORMAT(' ROSSBY   : ',10G12.4)

!         --------------------------------------------------------------

!*        5.    INVERT THE MATRIX.
!               ------------------

          DO J=1,IORDR*IORDR
            ZWSPH(J,IBUFSH)=ZWHOU(J,IBUFHO)
          ENDDO
          CALL SGECO(ZWSPH(1,IBUFSH),IORDR,IORDR,IWOR,ZCOND,ZSCR)
          CALL SGEDI(ZWSPH(1,IBUFSH),IORDR,IORDR,IWOR,ZDETA,ZSCR,1)

!         --------------------------------------------------------------

!*        6.    TESTING OF THE INVERSION.
!               -------------------------

          CALL SGEMM('N','N',IORDR,IORDR,IORDR,1.0,ZWSPH(1,IBUFSH),
     &               IORDR,ZWHOU(1,IBUFHO),IORDR,1.0,ZA,IORDR)

          IJ=1
!OCL NOVREC
          DO J=1,IORDR
            ZA(IJ)=ZA(IJ)-1.
            IJ=IJ+IORDR+1
          ENDDO

!         *** MAXIMUM ERROR  ***

          ZERRM=ABS(ZA(ISAMAX(IORDR*IORDR,ZA,1)))

!         *** ERROR IN L2 NORM ***

          ZERRL2=SNRM2(IORDR*IORDR,ZA,1)/REAL(IORDR)
          IF (LNMIPR) WRITE(NULOUT,
     &           '('' *** ERROR IN INVERSION OF MATRIX ***  '',
     &             '' MAX : '',E13.7,'' L2 : '',E13.7)') ZERRM,ZERRL2

!         --------------------------------------------------------------

!*        7.    STORING OF MATRICES, FREQUENCIES AND LTYPxx ARRAYS.
!*              ---------------------------------------------------

!*        7.1   SET UP  "FREQ" AND "FREQ2" ARRAYS (YOMNMI) :
!*              "FREQ" AND "FREQ2" ARE STORED IN ROUTINE GATHERFREQ

          DO J=1,IORDR
            ZZFREQ (JK,ICFRQ+J)=ZFREQR(J)
          ENDDO

!*        7.2   WRITE (ZWSPH) and (ZWHOU) ON "NSPHMO" and "NHOUMO" :

          ILEN=IORDR*IORDR
          IRLEN=((IORDR*IORDR-1)/512+1)*512
          IF(LIOHOU) THEN
            CALL MIOWRITE(NIOSPH,IREC,IRLEN,0,'WAIT')
            CALL MIOWRITE(NIOHOU,IREC,IRLEN,0,'WAIT')
          ELSE
            DO J=1,ILEN
              SPHBUF(NSTASPHB(IREC)+J)=ZWSPH(J,1)
              HOUBUF(NSTAHOUB(IREC)+J)=ZWHOU(J,1)
            ENDDO
          ENDIF

!*        7.3   SET UP COUNTERS FOR NEXT ZONAL WAVENUMBER "JM" :

          ICFRQ  = ICFRQ  + IORDR
          ICFREQ = ICFREQ + IORDR*2

!         ** END OF MAIN LOOP OVER M **
!         **                         **
!         *****************************

        ENDDO WAVE_LOOP

!       *** END OF LOOP OVER VERTICAL MODES ***
!       ***                                 ***
!       ***************************************

      ENDDO MODES_LOOP

      IF (LNMIPR) WRITE(NULOUT,
     &   '('' LOCAL VALUES OF ICFREQ= '',I6,'' IFREQ= '',I6)') ICFREQ,
     &   IFREQ

      IF(ICFREQ.NE.IFREQ) CALL ABOR1('SUMODE3E: ICFREQ WRONG')
      IF(IFLAG.EQ.0) CALL ABOR1('SUMODE3E: ABOR1 CALLED')

!*    8.1  GATHER FREQ AND FREQ2 CONTRIBUTIONS FROM OTHER PE'S. ONLY THE LOCAL
!*         WAVE NUMBERS ARE CALCULATED ON EACH PE. GLOBAL VERSIONS ARE KEPT ON
!          EACH PE IN ORDER TO KEEP THE NMI CODE SIMPLER.

      CALL GATHERFREQ(ZZFREQ,FREQ,FREQ2,KVIMOD,ICFRQ,ICFREQG)

      IF (LNMIPR) WRITE(NULOUT,
     &   '('' GLOBAL VALUES OF ICFREQ= '',I6,'' IFREQ= '',I6)') ICFREQG,
     &   IFREQG
      IF(ICFREQG.NE.IFREQG) CALL ABOR1('SUMODE3E: ICFREQG WRONG')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMODE3E
