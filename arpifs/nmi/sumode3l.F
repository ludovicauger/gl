      SUBROUTINE SUMODE3L(KVIMOD)


      USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NXMAX    ,NXPECG
      USE YOMLUN   , ONLY : NULOUT   ,NFREQ2   ,NLTYPE
      USE YOMNMIA  , ONLY : FILTR    ,NLEX     ,NTIDL    ,NFILTM   ,
     &            NFILTN   ,NFILTV   ,NOPTMAR  ,NOPTDIA  ,FILTPRD  ,
     &            LNMIDB   ,LEXTIDE  ,LRPIMP   ,LCONMO   ,LCOTYGR  ,
     &            LCOTYDB  ,LCOTYTD  ,LNMIFF
      USE YOMNMIB  , ONLY : LTYPGR   ,LTYPDB   ,LTYPTD   ,FREQ     ,
     &            FREQ2
      USE YOMCST   , ONLY : RPI      ,ROMEGA
      USE YOMJG    , ONLY : LJGBAL   ,LINBAL

#ifdef DOC

!**** *SUMODE3* - COMPUTE NORMAL MODES FOR MULTI-LEVEL MODEL

!     PURPOSE. - TO COMPUTE THE NORMAL MODES FOR A STRETCHED CO-
!     --------   ORDINATE MULTI-LEVEL MODEL ON THE SPHERE.
!              - STORING OF MATRICES OF FREQUENCIES        (EXPLICIT MODES)
!              - STORING OF "LTYPGR,LTYPDB,LTYPTD" ARRAYS  (EXPLICIT MODES)
!              - STORING OF HELP ARRAYS                    (IMPLICIT MODES)

!**   INTERFACE.
!     ----------
!        *CALL* *SUMODE3(KVIMOD)*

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

!     EXTERNALS.   NONE 
!     ---------- 

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        LARS ISAKSEN *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-05-05 (Split off from SUMODE3) 
!     ---------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!*       2.    INITIALIZATION.
!              ---------------

      ICVECT=0
      ICFREQ=0


!*       7.4   "FREQ" and "FREQ2" ARRAYS ON UNIT "NFREQ2"
!*             (LCONMO ==> SET UP or READ)

      ITEST=0

      IF (.NOT.LMESSP.AND..NOT.LECMWF) THEN
        REWIND(UNIT=NFREQ2)

        IF (LCONMO) THEN

!         FREQ and FREQ2 are WRITTEN :

          DO JK=1,KVIMOD
            WRITE(UNIT=NFREQ2,IOSTAT=ITEST)(FREQ (J,JK),J=1,3*NXPECG)
            IF (ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN WRITING FREQ ON UNIT NFREQ2 : ITEST='',I4)')
     &        ITEST
              CALL ABOR1('SUMODE3: PB WRITE ON UNIT NFREQ2')
            ENDIF
            WRITE(UNIT=NFREQ2,IOSTAT=ITEST)(FREQ2(J,JK),J=1,6*NXPECG)
            IF (ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN WRITING FREQ2 ON UNIT NFREQ2 : ITEST='',I4)')
     &        ITEST
              CALL ABOR1('SUMODE3: PB WRITE ON UNIT NFREQ2')
            ENDIF
          ENDDO
          WRITE(NULOUT,
     &    '('' FREQ AND FREQ2 ARE WRITTEN ON UNIT :'',I6)') NFREQ2

        ELSEIF (.NOT.(LRPIMP.AND.(NLEX.EQ.0))) THEN

!         FREQ and FREQ2 are READ :

          DO JK=1,KVIMOD
            READ (UNIT=NFREQ2,IOSTAT=ITEST)(FREQ (J,JK),J=1,3*NXPECG)
            IF(ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN READING FREQ ON UNIT NFREQ2 : ITEST='',I4)')
     &        ITEST
              CALL ABOR1('SUMODE3: PB READ ON UNIT NFREQ2')
            ENDIF
            READ (UNIT=NFREQ2,IOSTAT=ITEST)(FREQ2(J,JK),J=1,6*NXPECG)
            IF(ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN READING FREQ2 ON UNIT NFREQ2 : ITEST='',I4)')
     &        ITEST
              CALL ABOR1('SUMODE3: PB READ ON UNIT NFREQ2')
            ENDIF
          ENDDO
          WRITE(NULOUT,
     &    '(/,'' ********************************'',/,
     &        '' FREQ AND FREQ2 ARE READ ON UNIT : '',I6)') NFREQ2

        ENDIF
        CLOSE(UNIT=NFREQ2,STATUS='KEEP')
      ENDIF

!********************************************************
!*    Test if LTYPGR or LTYPDB or LTYPTD are changed ****
!********************************************************

      IF (.NOT.LMESSP.AND..NOT.LECMWF) REWIND(UNIT=NLTYPE)

      IF (LCONMO.OR.LCOTYGR.OR.LCOTYDB.OR.LCOTYTD) THEN

!*      7.5   "LTYPGR" ARRAY ON UNIT "NLTYPE" :
!*               |FREQ|.GE.FILTR(JK) ==> GRAVITY (.TRUE.)
!*               |FREQ|.LT.FILTR(JK) ==> ROSSBY  (.FALSE.)

        DO JK=1,KVIMOD

!*        DEFINE GRAVITY MODES FOR USE IN VARIATIONAL ANALYSIS
!*        OR NMI WITHOUT FREQUENCY FILTERING

          IF ( (NCONF/100.EQ.1.AND.LGUESS.AND.LJGBAL.AND..NOT.LINBAL)
     &        .OR. (.NOT.LNMIFF) ) THEN
            ICFREQ=0
            DO JM=0,NXMAX
              IORDR=3*(NXMAX-JM+1)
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
              DO J=1,INGW
                LTYPGR(ICFREQ+2*(J-1)+1,JK) = .TRUE.
                LTYPGR(ICFREQ+2*(J-1)+2,JK) = .TRUE.
              ENDDO
              DO J=1,INRO
                LTYPGR(ICFREQ+2*(INGW+J-1)+1,JK) = .FALSE.
                LTYPGR(ICFREQ+2*(INGW+J-1)+2,JK) = .FALSE.
              ENDDO
              DO J=1,INGE
                LTYPGR(ICFREQ+2*(INGW+INRO+J-1)+1,JK) = .TRUE.
                LTYPGR(ICFREQ+2*(INGW+INRO+J-1)+2,JK) = .TRUE.
              ENDDO
              ICFREQ = ICFREQ + IORDR*2
            ENDDO

!*        DEFINE FAST MODES FOR USE IN NMI WITH FREQUENCY FILTERING

          ELSE
            DO J=1,6*NXPECG
              LTYPGR(J,JK) = ABS(FREQ2(J,JK)) .GE. FILTR(JK)
            ENDDO
          ENDIF

          IF (.NOT.LMESSP.AND..NOT.LECMWF) THEN
            WRITE(UNIT=NLTYPE,IOSTAT=ITEST)(LTYPGR(J,JK),J=1,6*NXPECG)
            IF (ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN WRITING LTYPGR ON UNIT NLTYPE : ITEST='',I4)'
     &        ) ITEST
              CALL ABOR1('PB WRITE ON UNIT NLTYPE')
            ENDIF
          ENDIF
        ENDDO
        IF (.NOT.LMESSP.AND..NOT.LECMWF) THEN
          WRITE(NULOUT,'('' LTYPGR IS WRITTEN ON UNIT :'',I6)') NLTYPE
        ENDIF

!*      7.6   "LTYPDB" ARRAY ON UNIT "NLTYPE" :
!*             LTYPDB = .TRUE.  if :     M      from 0 to NFILTM
!*                                  N or L=N-M  from 0 to NFILTN   (NOPTDIA)
!*                                       K      from 1 to NFILTV
!*                                     |FREQ| <=  ZFRMAX=2*PI/(2*OMEGA*FILTPRD)

        ZFRMAX=2.*RPI/(2.*ROMEGA*FILTPRD)
        DO JK=1,KVIMOD
          DO J=1,6*NXPECG
            LTYPDB(J,JK) = .FALSE.
          ENDDO
          ICVECT = 0
          DO JM=0,NFILTM
            IORDR=3*(NXMAX-JM+1)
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
            IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.2) THEN
              ILMAX = NFILTN - JM
            ELSEIF (NOPTDIA.EQ.3.OR.NOPTDIA.EQ.4) THEN
              ILMAX = NFILTN
            ENDIF

!           The value of ILMAX is checked to avoid overflow at the beginning
!           and at the end of LTYPDB array (an overflow can occur if
!           NFILTN and NFILTM are close to NXMAX for the degenerate
!           case m=0...)

            IWMAX = MIN(ILMAX,INGW-1)
            IEMAX = MIN(ILMAX,INGE-1)
            IRMAX = MIN(ILMAX,INRO-1)

!           Westward gravity components :

            DO JJ = 2*INGW-2*IWMAX-1 , 2*INGW
              LTYPDB(ICVECT+JJ,JK) = ( (JK.LE.NFILTV) .AND.
     &          (ABS(FREQ2(ICVECT+JJ,JK)).LE.ZFRMAX) )
            ENDDO

!           Rossby components :

            DO JJ = 2*INGW+1 , 2*INGW+2*(IRMAX+1)
              LTYPDB(ICVECT+JJ,JK) = ( (JK.LE.NFILTV) .AND.
     &          (ABS(FREQ2(ICVECT+JJ,JK)).LE.ZFRMAX) )
            ENDDO

!           Eastward gravity components :

            DO JJ = 2*(INGW+INRO)+1 , 2*(INGW+INRO)+2*(IEMAX+1)
              LTYPDB(ICVECT+JJ,JK) = ( (JK.LE.NFILTV) .AND.
     &          (ABS(FREQ2(ICVECT+JJ,JK)).LE.ZFRMAX) )
            ENDDO
            ICVECT = ICVECT + IORDR*2
          ENDDO
          IF (.NOT.LMESSP.AND..NOT.LECMWF) THEN
            WRITE(UNIT=NLTYPE,IOSTAT=ITEST)(LTYPDB(J,JK),J=1,6*NXPECG)
            IF (ITEST.NE.0) THEN
              WRITE(NULOUT,
     &        '(''ERROR IN WRITING LTYPDB ON UNIT NLTYPE : ITEST='',I4)'
     &        ) ITEST
              CALL ABOR1('PB WRITE ON UNIT NLTYPE')
            ENDIF
          ENDIF
        ENDDO

        IF (.NOT.LMESSP.AND..NOT.LECMWF) WRITE(NULOUT,
     &    '('' LTYPDB IS WRITTEN ON UNIT :'',I6)') NLTYPE

!*       7.7   "LTYPTD" ARRAY ON UNIT "NLTYPE" :
!*              LTYPTD = .TRUE.  if
!*   --> M      equal 1 or 2
!*   --> L=N-M  from 0 to NTIDL
!*       (and JK from 1 to NVMODT in MOPRJ)
!*   --> Westward and Eastward propagating if NOPTMAR=1
!*       Westward propagating if NOPTMAR=2 (provided FILTR is correct)

!        M=1 --> 6*(NXMAX  )
!        M=2 --> 6*(NXMAX-1)

        ILONG = 6*(2*NXMAX-1)
        DO J=1,ILONG
          LTYPTD(J) = .FALSE.
        ENDDO
        ICVECT = 0
        DO JM=1,2
          IORDR = 3*(NXMAX-JM+1)
          INGE  = IORDR/3
          INGW  = INGE
          INRO  = INGE
          ILMAX = NTIDL
!         Westward gravity components :
          DO JJ = 2*INGW-2*ILMAX-1 , 2*INGW
            LTYPTD(ICVECT+JJ) = .TRUE.
          ENDDO
!         Rossby  westward components :
          DO JJ = 2*INGW+1 , 2*INGW+2*(ILMAX+1)
            LTYPTD(ICVECT+JJ) = .FALSE.
          ENDDO
!         Eastward gravity components :
          DO JJ = 2*(INGW+INRO)+1 , 2*(INGW+INRO)+2*(ILMAX+1)
            IF (NOPTMAR.EQ.1) LTYPTD(ICVECT+JJ) = .TRUE.
            IF (NOPTMAR.EQ.2) LTYPTD(ICVECT+JJ) = .FALSE.
          ENDDO
          ICVECT = ICVECT + IORDR*2
        ENDDO
        IF (.NOT.LMESSP) THEN
          WRITE(UNIT=NLTYPE,IOSTAT=ITEST)(LTYPTD(J),J=1,ILONG)
          IF (ITEST.NE.0) THEN
            WRITE(UNIT=NULOUT,FMT=
     &      '(''ERROR IN WRITING LTYPTD ON UNIT NLTYPE : ITEST='',I4)')
     &      ITEST
            CALL ABOR1('SUMODE3: PB WRITE ON UNIT NLTYPE')
          ENDIF
          WRITE(NULOUT,'('' LTYPTD IS WRITTEN ON UNIT :'',I6)') NLTYPE
        ENDIF

      ELSEIF (.NOT.(LRPIMP.AND.(NLEX.EQ.0))) THEN

!*       7.8   LOGICAL ARRAYS ARE READ ON UNIT "NLTYPE" :

        DO JK=1,KVIMOD
          READ (UNIT=NLTYPE,IOSTAT=ITEST)(LTYPGR(J,JK),J=1,6*NXPECG)
          IF(ITEST.NE.0) THEN
            WRITE(NULOUT,
     &       '(''ERROR IN READING LTYPGR ON UNIT NLTYPE : ITEST='',I4)'
     &       ) ITEST
            CALL ABOR1('SUMODE3: PB READ ON UNIT NLTYPE')
          ENDIF
        ENDDO
        WRITE(NULOUT,'('' LTYPGR IS READ ON UNIT : '',I6)') NLTYPE

!       TEST ON LTYPGR IN VARIATIONAL ANALYSIS

        IF (NCONF/100.EQ.1.AND.LGUESS.AND.LJGBAL.AND..NOT.LINBAL) THEN
          DO JK=1,KVIMOD
            ICFREQ=0
            DO JM=0,NXMAX
              IORDR=3*(NXMAX+1-JM)
              IF (JM.EQ.0) THEN
                INRO = IORDR/3 + 2
              ELSE
                INRO = IORDR/3
              ENDIF
              IIROS = 0
              DO J=1,2*IORDR
                IF (.NOT.LTYPGR(J,JK)) IIROS = IIROS + 1
              ENDDO
              IF (IIROS.NE.2*INRO)
     &         CALL ABOR1('TOO FEW DEGREES OF FREEDOM IN ROSSBY MODES')
            ENDDO
          ENDDO
        ENDIF

        IF (LNMIDB.OR.LEXTIDE) THEN
          DO JK=1,KVIMOD
            READ (UNIT=NLTYPE,IOSTAT=ITEST)(LTYPDB(J,JK),J=1,6*NXPECG)
            IF(ITEST.NE.0) THEN
              WRITE(NULOUT,
     &         '(''ERROR IN READING LTYPDB ON UNIT NLTYPE : ITEST='',
     &         I4)') ITEST
              CALL ABOR1('SUMODE3: PB READ ON UNIT NLTYPE')
            ENDIF
          ENDDO
          WRITE(NULOUT,'('' LTYPDB IS READ ON UNIT : '',I6)') NLTYPE
        ENDIF

        IF (LEXTIDE) THEN
          READ (UNIT=NLTYPE,IOSTAT=ITEST)(LTYPTD(J),J=1,6*(2*NXMAX-1))
          IF(ITEST.NE.0) THEN
            WRITE(NULOUT,
     &       '(''ERROR IN READING LTYPTD ON UNIT NLTYPE : ITEST='',I4)')
     &       ITEST
            CALL ABOR1('PB READ ON UNIT NLTYPE')
          ENDIF
          WRITE(NULOUT,'('' LTYPTD IS READ ON UNIT : '',I6)') NLTYPE
        ENDIF

      ENDIF
      IF (.NOT.LMESSP.AND..NOT.LECMWF) CLOSE(UNIT=NLTYPE,STATUS='KEEP')

!      **************************************************
!      **** End of test if LOGICAL arrays are changed ***
!      **************************************************

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMODE3L
