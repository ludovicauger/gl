      SUBROUTINE PRTDPST(KULOUT,KULRMS,KOBTOT,KOFFTOT)

!**** *PRTDPST* - PRINT STATISTICS OF OBSERVATION DEPARTURES
!****             (FROM CONTROL VARIABEL) FOR DIAGNOSTIC PURPOSES

!     Purpose.
!     -------
!           PRINT DEPARTURE STATISTICS OF EACH OBS TYPE, EACH
!     SUB OBS TYPE, EACH OBSERVED VARIABLE....
!           THE SUBROUTINE WILL HAVE TO BE ALTERED EVERY TIME THE
!     USE OF DATA IS REDEFINED. I.E. WHEN NEW OBSERVATION TYPES
!     OR SUB-TYPES ARE INTRODUCED, WHEN NEW SATELLITE ARE INTRODUCED,
!     WHEN 'AREA' IS REDEFINED FOR SOME DATA TYPE AND SO ON.

!**   Interface.
!**   ---------
!**   *CALL* * PRTDPST(KULOUT)*
!**         KULOUT:  logical unit for the output
!**         The common YOMOBA is an implicit INPUT AS IT
!**         CONTAINS THE OBSERVATIONS

!     Author: Erik Andersson
!     Date  : 91-10-10

!     Modifications
!     -------------
!     NONE
!     Heikki Jarvinen 95-09-20 : New CMA- file format
!     Mats Hamrud     95-10-20 : Extension for new vars
!     Fabrice Veerse  97-06-04 : Bug correction in jump test
!     Erik Andersson  97-01-08 : Prepare for RTOVS
!--------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
      USE YOMCT0   , ONLY : CNMEXP   ,NPROC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,MYSENDG ,MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP   ,NRESUPD
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCST   , ONLY : RPI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NGTHR1   ,NGTHR2   ,
     &            NPAOB    ,NSCATT   ,NRARAD
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC   ,
     &            NRETTBP  ,NRETTOC  ,NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMOMN   ,
     &            NCMIFC1
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMTVRAD , ONLY : NIDSAT   ,NIDSATS
      USE YOMANCS  , ONLY : RMDI
      USE YOMVAR   , ONLY : NSIM4D   ,NUPTRA

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

      PARAMETER (JPSTPL=16,JPNUML=25)
      REAL ZDPPL(3,NMXOTP,NMXSOBT,NMXAREA,NMXVAR,JPSTPL)
      REAL ZDPPLG(3,NMXOTP,NMXSOBT,NMXAREA,NMXVAR,JPSTPL)
      REAL ZSUM(NMXVAR)
      REAL ZCOMSEND(SIZE(ZDPPL))
      REAL ZCOMRECV(SIZE(ZDPPLG))
      CHARACTER*6 CLVAR(NMXVAR),CLA,CLOBT(NMXOTP)
      CHARACTER*6 , DIMENSION(10) :: CLSATOB=(/
     &             'METEOS','INDSAT','HIMAWA','GOES  ','undef.'
     &            ,'undef.','undef.','undef.','undef.','undef.'/)
      CHARACTER*6 , DIMENSION(30) :: CLSATEM=(/
     &              'NxxMS1','NxxET1','NxxNP1','NxxTS1','NxxTL1'
     &             ,'NxxMS1','NxxET1','NxxNP1','NxxTS1','NxxTL1'
     &             ,'NxxMS2','NxxET2','NxxNP2','NxxTS2','NxxTL2'
     &             ,'NxxMS2','NxxET2','NxxNP2','NxxTS2','NxxTL2'
     &             ,'NxxMS3','NxxET3','NxxNP3','NxxTS3','NxxTL3'
     &             ,'NxxMS3','NxxET3','NxxNP3','NxxTS3','NxxTL3'/)
      CHARACTER*6 , DIMENSION(10) :: CLAREA=(/
     &             'N.HEM ','TROPIC','S.HEM ','undef.','undef.'
     &            ,'undef.','undef.','undef.','undef.','undef.'/)
      LOGICAL LLF
      INTEGER ITOP(NMXVAR)
      INTEGER IVNML(JPNUML)
      INTEGER , DIMENSION(JPNUML) :: IVARL=(/
     &  1,2,3,4,5,6,7,7,7,8,8,9,10,10,11,12,12,13,14,15,1,2
     &             ,20,20,16 /)
      INTEGER , DIMENSION(JPSTPL) :: ISTPL=(/
     &   1000,850,700,500,400,300,250,200,150,100,70,50,30,20,10,0/)
      INTEGER , DIMENSION(24)  :: IVARCH=(/ 
     &              1,2,3,4,5,6,7,0,0, 8, 9,10,11,12,13, 0, 0, 0, 0,
! CHAN NO:          1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19
     &              0, 0,14,15,16 /)
! CHAN NO:         20 21 22 23 24
#include "fcobs.h"

      IBUFSEND = SIZE(ZCOMSEND)
      IBUFRECV = SIZE(ZCOMRECV)
      ISZFDP = SIZE(ZDPPL)
      ISAT=1
      DO JOBT = 1,NMXOTP
        CLOBT(JOBT)='undef.'
      ENDDO
      CLOBT(NSYNOP)='SYNOP '
      CLOBT(NAIREP)='AIREP '
      CLOBT(NSATOB)='SATOB '
      CLOBT(NDRIBU)='DRIBU '
      CLOBT(NTEMP )='TEMP  '
      CLOBT(NPILOT)='PILOT '
      CLOBT(NSATEM)='TOVS  '
      CLOBT(NPAOB )='PAOB  '
      CLOBT(NSCATT)='SCATT '
      CLOBT(NRARAD)='RAWRAD'
      DO JVAR=1,NMXVAR
        CLVAR(JVAR)='UNDEF'
      ENDDO  
      CLVAR(1) = 'U-COMP'
      CLVAR(2) = 'V-COMP'
      CLVAR(3) = ' DD   '
      CLVAR(4) = ' FF   '
      CLVAR(5) = 'USHEAR'
      CLVAR(6) = 'VSHEAR'
      CLVAR(7) = 'TEMPER'
      CLVAR(8) = 'HEIGHT'
      CLVAR(9) = 'THICKN'
      CLVAR(10)= 'RELHUM'
      CLVAR(11)= 'PWC   '
      CLVAR(12)= 'DEW-P.'
      CLVAR(13)= 'CL.RAD'
      CLVAR(14)= 'SIGM-0'
      CLVAR(15)= 'RAWRAD'
      CLVAR(16)= ' Q    '
      

!   U WIND COMPONENT,      IVAR=1
      IVNML( 1)=NVNUMB(1)
!   V WIND COMPONENT,      IVAR=2
      IVNML( 2)=NVNUMB(2)
!   DD WIND DIRECTION,     IVAR=3
      IVNML( 3)=NVNUMB(48)
!   FF WIND SPEED,         IVAR=4
      IVNML( 4)=NVNUMB(49)
!   DU WIND SHEAR COMPONE, IVAR=5
      IVNML( 5)=-999
!   DV WIND SHEAR COMPONE, IVAR=6
      IVNML( 6)=-999
!   T TEMPERATURE,         IVAR=7
      IVNML( 7)=NVNUMB(8)
!   T TEMPERATURE,         IVAR=7
      IVNML( 8)=NVNUMB(10)
!   T TEMPERATURE,         IVAR=7
      IVNML( 9)=NVNUMB(12)
!   Z(OR P) GEOPOTENTIAL (OR PRESS) IVAR=8
      IVNML(10)=NVNUMB(3)
!   Z(OR P) GEOPOTENTIAL (OR PRESS) IVAR=8
      IVNML(11)=NVNUMB(47)
!   DZ THICKNESS,          IVAR=9
      IVNML(12)=NVNUMB(4)
!   RH RELATIVE HUMIDITY,  IVAR=10
      IVNML(13)=NVNUMB(5)
!   RH RELATIVE HUMIDITY,  IVAR=10
      IVNML(14)=NVNUMB(7)
!   PWC,                   IVAR=11
      IVNML(15)=NVNUMB(6)
!   TD DEW POINT,          IVAR=12
      IVNML(16)=NVNUMB(9)
!   TD DEW POINT,          IVAR=12
      IVNML(17)=NVNUMB(11)
!   RCL CLEAR RADIANCE,    IVAR=13
      IVNML(18)=NVNUMB(50)
!   SIGMA ZERO,            IVAR=14
      IVNML(19)=NVNUMB(53)
!   RAW RADIANCE,          IVAR=15
      IVNML(20)=NVNUMB(51)
!   10M U-WIND             IVAR=1
      IVNML(21)=NVNUMB(56)
!   10 V-WIND              IVAR=2
      IVNML(22)=NVNUMB(57)
!   DD PRESCAT PRODUCT     IVAR= 20
      IVNML(23)=NVNUMB(61)
!   VV PRESCAT PRODUCT     IVAR= 20
      IVNML(24)=NVNUMB(62)
!   Q HUMIDITY             IVAR= 16
      IVNML(25)=NVNUMB(63)
!     ---------------------------------------------------------------

!*       1. INITIATE
!           --------

      WRITE(UNIT=KULOUT,FMT=9100)
 9100 FORMAT(10X,'STATISTICS OF DEPARTURES',/10X,26('*'))
      ZRPI6=RPI/6.

!*       1.4. STATISTICS BY PRESSURE LEVEL
!             ----------------------------
      DO JLEV = 1,JPSTPL
        DO JVARO = 1,NMXVAR
          DO JAREA = 1,NMXAREA
            DO JSOBT = 1,NMXSOBT
              DO JOBT = 1,NMXOTP
                ZDPPL(1,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
                ZDPPL(2,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
                ZDPPL(3,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
                ZDPPLG(1,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
                ZDPPLG(2,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
                ZDPPLG(3,JOBT,JSOBT,JAREA,JVARO,JLEV) = 0.
              ENDDO  
            ENDDO  
          ENDDO  
        ENDDO  
      ENDDO  

!     ---------------------------------------------------------------

!*       2. ACCUMULATE DEPARTURE STATISTICS
!           -------------------------------

!*          2.2   LOOP OVER OBS. (CMA) ARRAY

      DO JOBS = 1,KOBTOT
        IOBS = KOFFTOT+JOBS
        ICURPO = MOBPNT(IOBS)

!*          2.3.3 FIND OUT OB TYPE AND AREA OF REPORT

        IOBT   = INTREA(ROBSAR(ICURPO+NCMOTP))
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH, NARETBP, NARETOC)
        ICDTYPE= IBITS(ICMOCH, NCDTBP , NCDTOC )

        IF (IOBT.EQ.NSATEM) THEN
          ISOBT  = IBITS(ICMOCH, NRETTBP , NRETTOC)
        ELSE
          ISOBT=1
        ENDIF

        IF (IOBT .LT.1 .OR. IOBT .GT.NMXOTP ) CYCLE
        IF (ISOBT.LT.1 .OR. ISOBT.GT.NMXSOBT) CYCLE
        IF (IAREA.LT.1 .OR. IAREA.GT.NMXAREA) CYCLE

!*          2.3.4 LOOP BODY OF REPORT

        IRLN    = INTREA(ROBSAR(ICURPO+NCMRLN))
        ICMHLN  = INTREA(ROBSAR(ICURPO+NCMHLN))
        ICMBLN  = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))
        DO J = ICURPO+ICMHLN,ICURPO+IRLN-1,ICMBLN
          JRD = J + ICMBFL + ICMBRIL

!*                FIND DEPARTURE FROM X, JUMP IF NOT SET.
          ZDEP=ROBSAR(J+NCMOMN)
          IF (ZDEP.EQ.RMDI) CYCLE
          IF(.NOT.LECMWF.AND.NUPTRA.NE.NRESUPD) THEN
            IF (ROBSAR(JRD+NCMIFC1(NUPTRA+1)).EQ.RMDI) CYCLE
          ENDIF

!*                FIND IVAR FROM VARIABLE NUMBER (IVNM)
          IVAR=-999
          IVNM = INTREA(ROBSAR(J+NCMVNM))
          IXNM=ISRCHEQ(JPNUML,IVNML,1,IVNM)
          IF (IXNM.LT.1 .OR. IXNM.GT.JPNUML) CYCLE
          IVAR=IVARL(IXNM)

          IF (IOBT.EQ.NSATEM .AND. IVAR.EQ.13) THEN
!   OLD TYPE CMA HAD MSU CHANNEL NUMBERS=(100,200,300,400)
!   NOWADAYS MUS1-4 IS 21 TO 24 (21=MSU1).
            IOCHN = ROBSAR(J+NCMPPP)
            IF(IOCHN.GE.100 .AND. IOCHN.LE.400) IOCHN=IOCHN/100 + 20
            IF(IOCHN.LT.1 .OR. IOCHN.GT.24) CYCLE
            IPLEV=IVARCH(IOCHN)
          ELSEIF (IOBT.EQ.NSATEM) THEN
            IPPP=NINT(ROBSAR(J+NCMPRL))/100
            IPLEV=ISRCHILE(JPSTPL,ISTPL,1,IPPP)
          ELSE
            IPPP=NINT(ROBSAR(J+NCMPPP))/100
            IPLEV=ISRCHILE(JPSTPL,ISTPL,1,IPPP)
          ENDIF

          IF (IPLEV.LT.1 .OR. IPLEV.GT.JPSTPL)      CYCLE

          ZDPPL(1,IOBT,ISOBT,IAREA,IVAR,IPLEV) =
     &     ZDPPL(1,IOBT,ISOBT,IAREA,IVAR,IPLEV) + 1
          ZDPPL(2,IOBT,ISOBT,IAREA,IVAR,IPLEV) =
     &     ZDPPL(2,IOBT,ISOBT,IAREA,IVAR,IPLEV) + ZDEP
          ZDPPL(3,IOBT,ISOBT,IAREA,IVAR,IPLEV) =
     &     ZDPPL(3,IOBT,ISOBT,IAREA,IVAR,IPLEV) + ZDEP*ZDEP

        ENDDO

!*          2.3.5 NEXT REPORT
      ENDDO

!           -----------------------------------------------------------

      ZDPPLG(:,:,:,:,:,:) = ZDPPL(:,:,:,:,:,:)

!     2.    Send local arrays to all other PEs
!           ----------------------------------

      IF (NPROC.GT.1) THEN
        ITAG = MTAGCOST
        ZCOMSEND(1:ISZFDP) = RESHAPE(ZDPPL,SHAPE(ZCOMSEND))
        DO JROC=1,NPROC-1+NCOSTLAG

          IF (JROC.LT.NPROC) THEN
            ISEND = MYSENDG(JROC)
            CALL MPE_SEND(ZCOMSEND,IBUFSEND,MREALT,NPRCIDS(ISEND),
     &       ITAG,0,0,0,IERR)
            IF(IERR.LT.0) CALL ABOR1(' GATHERDPPL : ERROR IN MPE_SEND')
          ENDIF

          IF (JROC.GT.NCOSTLAG) THEN
            IRECV = MYRECVG(JROC)
            CALL MPE_RECV(ZCOMRECV,IBUFRECV,MREALT,NPRCIDS(IRECV),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR.LT.0) CALL ABOR1(' GATHERDPPL : ERROR IN MPE_RECV')

            IF (ILREC.NE.SIZE(ZDPPLG)) 
     &       CALL ABOR1
     &       ('GATHERDPPL : RECEIVED MESSAGE HAS WRONG LENGTH')

            ZDPPLG(:,:,:,:,:,:) = ZDPPLG(:,:,:,:,:,:)+
     &       RESHAPE(ZCOMRECV(1:ISZFDP),SHAPE(ZDPPLG))

          ENDIF
        ENDDO
      ENDIF

!     ---------------------------------------------------------------

!*       4. PRINT OUT
!           ---------

!*       4.4. STATISTICS BY P-LEVEL, ZDPPLG.
!             ------------------------------------------------------------
!   WE PRINT THE ACCUMULATED QUANTITIES AND CORRESPONDING SAMPLE
!   SIZES.
      WRITE(KULOUT,*)
      WRITE(KULOUT,*) '     STATISTICS ACCORDING TO TYPE/VAR/P-LEVEL'
      WRITE(KULOUT,'(5X,42(''*''),/)')

      IHOUR=NINT(REAL(NSSSSS)/3600.)
      WRITE(KULRMS,*) '     STATISTICS ACCORDING TO TYPE/VAR/P-LEVEL'
      WRITE(KULRMS,'(5X,42(''*''))')
      WRITE(KULRMS,'(1X,I8.8,I2.2,A4)') NINDAT,IHOUR,CNMEXP(1:4)
      WRITE(KULRMS,'(1X,16I8)') (ISTPL(J),J=1,JPSTPL)
      WRITE(KULRMS,'(1X,16I8)') (ISRCHEQ(24,IVARCH,1,J),J=1,JPSTPL)

      DO JOBT =1,NMXOTP
        LLF=.TRUE.

        DO JSOBT =1,NMXSOBT
          DO JAREA =1,NMXAREA

            ZSUMT=0.
            DO JVAR=1,NMXVAR
              ZSUM(JVAR)=0.
              ITOP(JVAR)=0
              DO J=1,JPSTPL
                ZSUM(JVAR)=ZSUM(JVAR)+ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J)
                IF (ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J).NE.0.) 
     &            ITOP(JVAR)=J
              ENDDO
              ZSUMT=ZSUMT+ZSUM(JVAR)
            ENDDO
            IF (ZSUMT.EQ.0.) CYCLE

            IF (LLF) THEN
              IF (JOBT.EQ.NSATEM) THEN
                WRITE(KULOUT,'(/,1X,A,16I8)') 'CHANNEL'
     &           ,(ISRCHEQ(24,IVARCH,1,J),J=1,JPSTPL)
              ELSE
                WRITE(KULOUT,'(/,1X,A,16I8)')
     &           'P-LEVEL',(ISTPL(J),J=1,JPSTPL)
              ENDIF
              WRITE(KULOUT,'(1X,136(''*''))')
              WRITE(KULOUT,'(3(1X,A,I4))') ' NSIM4D: ',NSIM4D
     &         ,' NTSLOTNO: ',NTSLOTNO
     &         ,' KULRMS: ',KULRMS
              LLF=.FALSE.
            ENDIF

            IF(JOBT.EQ.NSATEM) THEN
              IOA=(JSOBT-1)*10+JAREA
              CLA=CLSATEM(IOA)
              IF(JAREA.EQ.1.OR.JAREA.EQ.2) THEN
                ISAT=1
                IF(ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2) THEN
                  WRITE(CLA(2:3),'(I2)') NIDSAT(ISAT)
                ELSE
                  WRITE(CLA(2:3),'(I2)') NIDSATS(ISAT)
                ENDIF
              ELSEIF(JAREA.EQ.3.OR.JAREA.EQ.4) THEN
                ISAT=2
                IF(ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2) THEN
                  WRITE(CLA(2:3),'(I2)') NIDSAT(ISAT)
                ELSE
                  WRITE(CLA(2:3),'(I2)') NIDSATS(ISAT)
                ENDIF
              ENDIF
            ELSEIF(JOBT.EQ.NSATOB) THEN
              CLA=CLSATOB(JAREA)
            ELSE
              CLA=CLAREA(JAREA)
            ENDIF

            WRITE(KULOUT,'(/,1X,2A,A,I2,2A)') 'OBS TYPE: ',CLOBT(JOBT)
     &       ,'   SUB-TYPE: ',JSOBT,'   AREA: ',CLA

            DO JVAR =1,NMXVAR
              IF (ZSUM(JVAR).EQ.0.) CYCLE
              WRITE(KULRMS,'(1X,I2,A6,2I2,A6,I4,I4)') JOBT,CLOBT(JOBT)
     &         ,JSOBT,JAREA,CLA,NSIM4D,NTSLOTNO

              WRITE(KULOUT,'(1X,A6,1X,16ES8.2E1)') CLVAR(JVAR)
     &         ,(ZDPPLG(2,JOBT,JSOBT,JAREA,JVAR,J)/
     &         MAX(ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J),1.),J=1,ITOP(JVAR))
              WRITE(KULRMS,'(1X,I2,A6,16ES8.2E1)') JVAR,CLVAR(JVAR)
     &         ,(ZDPPLG(2,JOBT,JSOBT,JAREA,JVAR,J)/
     &         MAX(ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J),1.),J=1,JPSTPL)

              WRITE(KULOUT,'(8X,16ES8.2E1)')
     &         (SQRT(MAX(ZDPPLG(3,JOBT,JSOBT,JAREA,JVAR,J)
     &         /MAX(ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J),1.),0.))
     &         ,J=1,ITOP(JVAR))
              WRITE(KULRMS,'(3X,16ES8.2E1)')
     &         (SQRT(MAX(ZDPPLG(3,JOBT,JSOBT,JAREA,JVAR,J)
     &         /MAX(ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J),1.),0.)),
     &         J=1,JPSTPL)
              WRITE(KULOUT,'(3X,I6,''-'',I5,15I8)') NINT(ZSUM(JVAR))
     &         ,(NINT(ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J)),J=1,ITOP(JVAR))
              WRITE(KULRMS,'(3X,16ES8.2E1)')
     &         (ZDPPLG(1,JOBT,JSOBT,JAREA,JVAR,J),J=1,JPSTPL)

            ENDDO
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE PRTDPST
