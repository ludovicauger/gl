SUBROUTINE CAVISO( YDODB, KSY , KAI , KSB , KDR , KTP , KPL , KST )
!-----------------------------------------------------------------------
!   CAVISO : Visualisation des observations
!   ------
!     auteur       : Ph. Caille   01/92

!     modifications:
!       D.Puech     03/2019  Cleaning and new odb calls
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE PARDIMO  , ONLY : JPNOTP
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
USE YOMCST   , ONLY : RG
USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT
USE YOMOBA   , ONLY : MNBOTP
USE YOMCOCTP , ONLY : NAIREP   
USE VARNO_MODULE, ONLY : VARNO
USE QAKEKI   , ONLY : NFLFINAL, NFLFG, NFLDEPAR, NFLBLACK, NFLCAN
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

!-----------------------------------------------------------------------

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR, ROBODY
TYPE(LL)              :: WHERE_CONDS

INTEGER(KIND=JPIM),INTENT(IN)    :: KSY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST

!-----------------------------------------------------------------------

CHARACTER :: CLINDIC*8,CLOCOT*132,CLEBLAN*132
CHARACTER :: CLWAG1*3,CLWAG2*4,CLWAG3*19,CLWAG4*8,CLWAG5(3)*9
CHARACTER :: CLWAG6(3)*10,CLWAG7(2)*7,CLWAG8(2)*10
INTEGER(KIND=JPIM) :: IOBS(JPNOTP),ICQW(16),ICQU
REAL(KIND=JPRB) :: ZVAL(10)

INTEGER(KIND=JPIM) :: IBODY, IFLG, IN, &
 & IRET, IRETB, IOTP, IPHV, IRDFL, ISYN, IVNM, &
 & J1, JOBS, JCQ, JVAL, IOCH_INS
REAL(KIND=JPRB) :: ZMULTI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "qabitu.func.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAVISO',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

CLEBLAN(:) = ' '

IOBS( 1) = KSY
IOBS( 2) = KAI
IOBS( 3) = KSB
IOBS( 4) = KDR
IOBS( 5) = KTP
IOBS( 6) = KPL
IOBS( 7) = KST
IOBS( 8) = 0
IOBS( 9) = 0
IOBS(10) = 0

ZMULTI = 100000.

WRITE (NULOUT,"(/,6X,25('*'),/,6X,'*    Debut de CAVISO    *',/,6X,25('*'),/)")

IRET = YDODB%SELECT('caviso_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IRETB = YDODB%SELECT('caviso_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()

!-----------------------------------------------------------------------
!  - 1 -  Impressions
!         -----------

!  boucle sur les types d'observations
DO J1 = 1,JPNOTP
  IF (IOBS(J1)<0 .OR. IOBS(J1)>MNBOTP(J1)) IOBS(J1) = MNBOTP(J1)
  IF ( IOBS(J1) == 0 ) CYCLE
  WRITE (NULOUT,"(/,1x,35('*'),/,' *  Type d''observation numero ',I1, &
    & '   * ',/,1x,35('*'),/)") J1

!  boucle sur les observations
  IN=0
  DO JOBS = 1,NOBTOT
    IF (IN >= IOBS(J1)) CYCLE
    IN = IN+1
    IOTP = ROBHDR%HDR%OBSTYPE(JOBS)
    IF (IOTP /= J1) CYCLE
    IF (LELAM.AND.ROBHDR%HDR%TRLAT(JOBS) == RMDI) CYCLE

    CLOCOT = CLEBLAN

!  impression de la locomotive
    CLOCOT(1:5)  = 'Loco '

      WRITE (CLOCOT(6:16),'(I11)') INT(MOD( ROBHDR%HDR%SEQNO(JOBS) , ZMULTI ))

      WRITE (CLOCOT(17:20),'(I4)') INT(ROBHDR%HDR%SORTBOX(JOBS))

      WRITE (CLOCOT(21:23),'(I3)') IOTP

    CLOCOT(25:37) = '             '
    WRITE (CLOCOT(34:36),'(I3)') INT(ROBHDR%HDR%CODETYPE(JOBS))
    IF ( IOTP == NAIREP ) THEN
      IOCH_INS = ROBHDR%HDR%INSTRUMENT_TYPE(JOBS)
      ISYN = KBITLU(IOCH_INS,11,5)
      IPHV = KBITLU(IOCH_INS,16,5)
      WRITE (CLOCOT(30:30),'(I1)') KBITLU(IOCH_INS,16,5)
      WRITE (CLOCOT(32:32),'(I1)') KBITLU(IOCH_INS,11,5)
    ELSE
      WRITE (CLOCOT(30:32),'(I3)') INT(ROBHDR%HDR%INSTRUMENT_TYPE(JOBS))
    ENDIF
    WRITE (CLOCOT(28:28),'(I1)') INT(ROBHDR%HDR%RETRTYPE(JOBS))

      WRITE (CLOCOT(37:43),'(F7.2)') ROBHDR%HDR%LAT(JOBS) * RDEGREES

      WRITE (CLOCOT(44:51),'(F8.2)') ROBHDR%HDR%LON(JOBS) * RDEGREES

      WRITE (CLOCOT(52:60),'(I9)') INT(ROBHDR%HDR%DATE(JOBS))

      WRITE (CLOCOT(61:67),'(I7)') INT(ROBHDR%HDR%TIME(JOBS))

    CLOCOT(69:76) = TRANSFER(ROBHDR%HDR%STATID(JOBS),CLINDIC)

    CLOCOT(77:82) = '  --- '
    IF ( ROBHDR%HDR%STALT(JOBS) /= RMDI ) WRITE (CLOCOT(77:82),'(F6.0)') ROBHDR%HDR%STALT(JOBS)

    WRITE (CLOCOT(83:86),'(I4)') ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)

    WRITE (NULOUT,"(11X,'Observation numero ',I4,//,11X, &
     & 'ONM   BOX OTP ----OCH----   LAT     LON     DAT     ETM    SID     ALT   NLV', &
     & /,A132,/)") JOBS,CLOCOT
    WRITE (NULOUT,"('VNM RDFL fina cq K cq E lino cod.uti.   PPP      PRL    ',&
     & '  PIO        VAR       OMF       OMN    FOE    FGE      ',&
     & 'FGC1      FGC2 ')")

!  impression des wagons
    DO IBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)

      CLWAG1 = ' - '
      CLWAG2 = ' -- '
      CLWAG3 = ' --   --   --   -- '
      CLWAG4 = '  ----  '
      CLWAG5 = '   ---   '
      CLWAG6 = '     ---  '
      CLWAG7 = '  ---  '
      CLWAG8 = '     ---  '
      ICQU   = -1
      ICQW   = -1

      IVNM     = ROBODY%BODY%VARNO(IBODY)
      IRDFL    = ROBODY%BODY%DATUM_RDBFLAG(IBODY)
      IFLG     = ROBODY%BODY%DATUM_ANFLAG(IBODY)
      ZVAL( 1) = ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
      ZVAL( 2) = ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)
      ZVAL( 3) = ROBODY%BODY%MF_LOG_P(IBODY)
      ZVAL( 4) = ROBODY%BODY%OBSVALUE(IBODY)
      ZVAL( 5) = ROBODY%BODY%FG_DEPAR(IBODY)
      ZVAL( 6) = ROBODY%BODY%AN_DEPAR(IBODY)
      ZVAL( 7) = ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)
      ZVAL( 8) = ROBODY%ERRSTAT%FG_ERROR(IBODY)
      ZVAL( 9) = ROBODY%BODY%QC_PGE(IBODY)
      ZVAL(10) = ROBODY%BODY%QC_L(IBODY)

      IF ( IVNM == VARNO%Z .OR. IVNM == VARNO%DZ ) THEN
        IF ( ZVAL(5) /= RMDI ) ZVAL(5) = ZVAL(5) / RG
        IF ( ZVAL(6) /= RMDI ) ZVAL(6) = ZVAL(6) / RG
        IF ( ZVAL(7) /= RMDI ) ZVAL(7) = ZVAL(7) / RG
        IF ( ZVAL(8) /= RMDI ) ZVAL(8) = ZVAL(8) / RG
      ENDIF

        WRITE (CLWAG1,'(I3)') IVNM

      IF ( IRDFL == NMDI ) THEN
        CLWAG2 = ' ---'
      ELSE
        ICQW( 1) = KBITLU(IRDFL,18,1) ! datum_rdbflag_t varno_override
        ICQW( 2) = KBITLU(IRDFL,19,1) ! datum_rdbflag_t varno_flag bit1
        ICQW( 3) = KBITLU(IRDFL,22,1) ! datum_rdbflag_t judged_prev_an bit1
        ICQW( 4) = KBITLU(IRDFL,24,1) ! datum_rdbflag_t varno_used_prev_an
        DO JCQ=1,4
          WRITE (CLWAG2(JCQ:JCQ),'(I1)') ICQW(JCQ)
        ENDDO
      ENDIF
      
      IF ( IRDFL == NMDI ) THEN
        CLWAG3 = '        ---        '
      ELSE
        CLWAG3 = ''
        DO JCQ=1,4
          WRITE (CLWAG3(JCQ:JCQ),'(I1)') KBITLU(IFLG,NFLFINAL+JCQ,1)
          WRITE (CLWAG3(JCQ+5:JCQ+5),'(I1)') KBITLU(IFLG,NFLDEPAR+JCQ,1)
          WRITE (CLWAG3(JCQ+10:JCQ+10),'(I1)') KBITLU(IFLG,NFLFG+JCQ,1)
          WRITE (CLWAG3(JCQ+15:JCQ+15),'(I1)') KBITLU(IFLG,NFLBLACK+JCQ,1)
        ENDDO
      ENDIF

      CLWAG4 = '   ---  '
      IF ( IFLG /= NMDI ) THEN
        ICQU = KBITLU(IFLG,NFLCAN ,1)
        WRITE (CLWAG4(7:7),'(I1)') ICQU 
      ENDIF

      DO JVAL = 1 , 3
        IF ( ZVAL(JVAL) /= RMDI ) WRITE (CLWAG5(JVAL),'(F9.1)') ZVAL(JVAL)
      ENDDO

      DO JVAL = 1 , 3
        IF ( ZVAL(JVAL+3) /= RMDI )&
         & WRITE (CLWAG6(JVAL),'(F10.2)') ZVAL(JVAL+3)
      ENDDO

      IF ( ZVAL(7) /= RMDI ) WRITE (CLWAG7(1),'(F7.2)') ZVAL(7)
      IF ( ZVAL(8) /= RMDI ) WRITE (CLWAG7(2),'(F7.2)') ZVAL(8)

      IF ( ZVAL( 9) /= RMDI ) WRITE (CLWAG8(1),'(F10.2)') ZVAL( 9)
      IF ( ZVAL(10) /= RMDI ) WRITE (CLWAG8(2),'(F10.2)') ZVAL(10)

      WRITE (NULOUT,"(A3,1X,A4,1X,A19,1X,A8,3A9,3A10,2A7,2A10)") CLWAG1,CLWAG2,CLWAG3,CLWAG4,&
       & CLWAG5,CLWAG6,CLWAG7,CLWAG8

    ENDDO

    WRITE (NULOUT,*) ' '
  ENDDO

ENDDO

WRITE (NULOUT,"(/,6X,23('*'),/,6X,'*    Fin de CAVISO    *',/,6X,23('*'),/)")

IRET = YDODB%PUT(ROBHDR)
IRETB = YDODB%PUT(ROBODY)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAVISO',1,ZHOOK_HANDLE)

END SUBROUTINE CAVISO
