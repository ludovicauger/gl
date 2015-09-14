#ifdef VPP
! Fujitsu compiler bug 9606
!OCL SCALAR
#endif
SUBROUTINE PRTJO(YDDIM)

!**** *PRTJO* - PRINT DIFFERENT TERMS OF THE COST FUNCTION FROM THE
!****            DIAGNOSTIC JO-TABLE

!     Purpose.
!     -------
!           PRINT DIFFERENT TERMS OF THE COST FUNCTION IN ORDER TO
!     FIND OUT THE RESPECTIVE CONTRIBUTIONS OF EACH OBS TYPE, EACH

!     SUB OBS TYPE, EACH OBSERVED VARIABLE....
!**   Interface.
!**   ---------
!**   *CALL* * PRTJO*
!**         The common YOMCOSJO is an implicit INPUT of SUDIMO  AS IT
!**         CONTAINS THE COST FUNCTION TABLE JOT.

!     AUTHOR.
!     -------
!      Author: Jean Pailleux
!      Date  : 89-12-29

!     Modifications
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Tremolet    29-May-2008 Print Jo table by bins
!      A. Geer          22-Nov-2010 Event summary table 
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARDIMO  , ONLY : JPXVAR
USE YOMANCS  , ONLY : RMDI
USE YOMCMA   , ONLY : NMXOTP
USE YOMLUN   , ONLY : NULOUT, RESERVE_LUN, FREE_LUN
USE YOMCOSJO , ONLY : JOT, CVAR_NAME, NPRTBINS, JPST
USE YOMCT0   , ONLY : LSCREEN, LOBSC1, NCONF, LGUESS
USE YOMVAR   , ONLY : NSIM4D, NUPTRA
USE YOMDIAGVAR,ONLY : DIAG_4DVAR
USE YOMNMEV  , ONLY : NODEV1
USE YOMCHEV  , ONLY : CH1EVENT
USE YOMMP0   , ONLY : MYPROC
IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
REAL(KIND=JPRB)    :: ZJOSUM,ZCOST,ZRMS_OBSERR,ZRMS_BGERR,ZJOTOT
REAL(KIND=JPRB)    :: ZSTATUS(JPST), ZEVENT1(NODEV1)
INTEGER(KIND=JPIM) :: JOTP, JCTP, JVAR, IJOSUM,ICOUNT,IJOTOT,JBIN,ISTAT
INTEGER(KIND=JPIM) :: IEV(NODEV1), IULTMP
CHARACTER(LEN=16) ::  CLJOB
LOGICAL :: LLEMPTY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PRTJO',0,ZHOOK_HANDLE)
ASSOCIATE(NSMAX=>YDDIM%NSMAX)
!     ------------------------------------------------------------------

! Prepare event number list for printing later
DO ISTAT=1,NODEV1
  IEV(ISTAT)=ISTAT
ENDDO

! Print the JO table
IF(LSCREEN) THEN
  CLJOB='SCREENING JOB   '
ELSEIF(LOBSC1) THEN
  CLJOB='TRAJECTORY JOB  '
ELSE
  CLJOB='MINIMISATION JOB'
ENDIF

IF (NPRTBINS>1) THEN
  DO JBIN=NPRTBINS,1,-1
    WRITE(NULOUT,'(/,A,I2,A,A,A,I4.4,3(A,I4))') &
     & ' Jo sub-table (sub-window ',JBIN,'),',CLJOB,' T',NSMAX,&
     & ' NCONF= ',NCONF,' NSIM4D= ',NSIM4D,' NUPTRA= ',NUPTRA  
    WRITE(NULOUT,*) &
     & '====================================================================='//&
     & '===================='

    ZRMS_BGERR=0.0_JPRB
    ZJOTOT=0.0_JPRB
    IJOTOT=0
    DO JOTP=1,NMXOTP
      ZJOSUM=0.0_JPRB
      IJOSUM=0
      WRITE(NULOUT,*)
      WRITE(NULOUT,'(8X,A,I5,A,A32)') &
       & 'Obstype ',JOTP,' === ',JOT(JOTP)%NAME  
      WRITE(NULOUT,'(8X,A)') &
       & '--------------------------------------------------'  
    
      DO JCTP=1,JOT(JOTP)%SIZE
        IF(ANY(JOT(JOTP)%JOST(JCTP)%COUNT(:,JBIN) /= 0)) THEN
          WRITE(NULOUT,'(12X,A,I5,A,A32)') &
           & 'Codetype ',JOT(JOTP)%JOST(JCTP)%CODETYPE,' === ',&
           & JOT(JOTP)%JOST(JCTP)%SNAME  
          WRITE(NULOUT,'(16X,2A)') &
           & 'Variable          DataCount          Jo_Costfunction'&
           & ,'         JO/n       ObsErr      BgErr'  
        ENDIF
        DO JVAR=1,JPXVAR
          ICOUNT  =     JOT(JOTP)%JOST(JCTP)%COUNT(JVAR,JBIN)
          ZCOST   =     JOT(JOTP)%JOST(JCTP)%COST(JVAR,JBIN)
          ZRMS_OBSERR = JOT(JOTP)%JOST(JCTP)%OBSERR(JVAR)
          IF(LGUESS) ZRMS_BGERR  = JOT(JOTP)%JOST(JCTP)%BGERR(JVAR)
          IF(ICOUNT /= 0) THEN
            IF(ZRMS_OBSERR /= 0) &
             & ZRMS_OBSERR = SQRT(ZRMS_OBSERR/ICOUNT)
            IF(LGUESS .AND. ZRMS_BGERR > 0.0_JPRB .AND. ZRMS_BGERR /= RMDI) &
             & ZRMS_BGERR  = SQRT(ZRMS_BGERR /ICOUNT)
            IF(ZRMS_BGERR /= RMDI) THEN
              WRITE(NULOUT,'(12X,A10,3X,I10,3X,G27.13,3X,F8.2,1X,2(2X,E10.3))') &
             &  CVAR_NAME(JVAR),ICOUNT,ZCOST,ZCOST/ICOUNT,ZRMS_OBSERR,ZRMS_BGERR
            ELSE
              WRITE(NULOUT,'(12X,A10,3X,I10,3X,G27.13,3X,F8.2,3X,E10.3,4X,A4)') &
             &  CVAR_NAME(JVAR),ICOUNT,ZCOST,ZCOST/ICOUNT,ZRMS_OBSERR,'RMDI'
            ENDIF
            IJOSUM=IJOSUM + ICOUNT
            ZJOSUM=ZJOSUM + ZCOST
          ENDIF
        ENDDO
      ENDDO
      ZJOTOT=ZJOTOT+ZJOSUM
      IJOTOT=IJOTOT+IJOSUM
      IF(IJOSUM /= 0) THEN
        WRITE(NULOUT,'(25X,A)') &
         & '----------   ---------------------------   --------'  
        WRITE(NULOUT,'(7X,A,I2,2x,A,2x,I10,3X,G27.13,3X,F8.2)') &
         & 'ObsType ',JOTP,' Total: ',IJOSUM,ZJOSUM,ZJOSUM/IJOSUM  
      ENDIF
    ENDDO
    WRITE(NULOUT,*)
    WRITE(NULOUT,*) &
     & ' ---------------------------------------------------------------------------'  
    IF (IJOTOT > 0) THEN
      WRITE(NULOUT,'(13X,A,I2,A,I10,3X,G27.13,3X,F8.2)') &
       & 'Jo Part ',JBIN,' : ',IJOTOT,ZJOTOT,ZJOTOT/IJOTOT  
    ELSE
      WRITE(NULOUT,'(13X,A,I2,A,I10,3X,G27.13,3X,A8)') &
       & 'Jo Part ',JBIN,' : ',IJOTOT,ZJOTOT,'********'  
    ENDIF
    WRITE(NULOUT,*) &
     & ' ==========================================================================='  
    WRITE(NULOUT,*)
  ENDDO
  WRITE(NULOUT,*)
  WRITE(NULOUT,*) ' End of Jo sub-tables'
ENDIF

WRITE(NULOUT,'(/,A,A,A,I4.4,3(A,I5))') &
 & ' Diagnostic JO-table (JOT) ',CLJOB,' T',NSMAX,&
 & ' NCONF= ',NCONF,' NSIM4D= ',NSIM4D,' NUPTRA= ',NUPTRA  
WRITE(NULOUT,*) &
 & '====================================================================='//&
 & '===================='

ZRMS_BGERR=0.0_JPRB
ZJOTOT=0.0_JPRB
IJOTOT=0
DO JOTP=1,NMXOTP
  ZJOSUM=0.0_JPRB
  IJOSUM=0
  WRITE(NULOUT,*)
  WRITE(NULOUT,'(6X,A,I5,A,A32)') &
   & 'Obstype ',JOTP,' === ',JOT(JOTP)%NAME  
  WRITE(NULOUT,'(6X,A)') &
   & '--------------------------------------------------'  

  DO JCTP=1,JOT(JOTP)%SIZE
    IF(ANY(JOT(JOTP)%JOST(JCTP)%COUNT(:,:) /= 0)) THEN
      WRITE(NULOUT,'(8X,A,I5,A,A32)') &
       & 'Codetype ',JOT(JOTP)%JOST(JCTP)%CODETYPE,' === ',&
       & JOT(JOTP)%JOST(JCTP)%SNAME  
      WRITE(NULOUT,'(10X,2A)') &
       & 'Variable          DataCount          Jo_Costfunction'&
       & ,'         JO/n       ObsErr      BgErr'  
    ENDIF
    DO JVAR=1,JPXVAR
      ICOUNT  = SUM(JOT(JOTP)%JOST(JCTP)%COUNT(JVAR,:))
      ZCOST   = SUM(JOT(JOTP)%JOST(JCTP)%COST(JVAR,:))
      ZRMS_OBSERR = JOT(JOTP)%JOST(JCTP)%OBSERR(JVAR)
      IF(LGUESS) ZRMS_BGERR  = JOT(JOTP)%JOST(JCTP)%BGERR(JVAR)
      IF(ICOUNT /= 0) THEN
        IF(ZRMS_OBSERR /= 0) &
         & ZRMS_OBSERR = SQRT(ZRMS_OBSERR/ICOUNT)
        IF(LGUESS .AND. ZRMS_BGERR > 0.0_JPRB .AND. ZRMS_BGERR /= RMDI) &
         & ZRMS_BGERR  = SQRT(ZRMS_BGERR /ICOUNT)
        IF(ZRMS_BGERR /= RMDI) THEN
          WRITE(NULOUT,'(12X,A10,3X,I10,3X,G27.13,3X,F8.2,1X,2(2x,E10.3))') &
         & CVAR_NAME(JVAR),ICOUNT,ZCOST,ZCOST/ICOUNT,ZRMS_OBSERR,ZRMS_BGERR
        ELSE
          WRITE(NULOUT,'(12X,A10,3X,I10,3X,G27.13,3X,F8.2,1X,3X,E10.3,4X,A4)') &
         & CVAR_NAME(JVAR),ICOUNT,ZCOST,ZCOST/ICOUNT,ZRMS_OBSERR,'RMDI'
        ENDIF
        IJOSUM=IJOSUM + ICOUNT
        ZJOSUM=ZJOSUM + ZCOST
      ENDIF
    ENDDO
  ENDDO
  ZJOTOT=ZJOTOT+ZJOSUM
  IJOTOT=IJOTOT+IJOSUM
  IF(IJOSUM /= 0) THEN
    WRITE(NULOUT,'(25X,A)') &
     & '----------   ---------------------------   --------'  
    WRITE(NULOUT,'(5X,A,I2,A,I10,3X,G27.13,3X,F8.2)') &
     & 'ObsType ',JOTP,' Total: ',IJOSUM,ZJOSUM,ZJOSUM/IJOSUM  
  ENDIF
ENDDO
WRITE(NULOUT,*)
WRITE(NULOUT,*) &
 & ' ---------------------------------------------------------------------------'  
IF (IJOTOT > 0) THEN
  WRITE(NULOUT,'(8X,A,2x,I10,3X,G27.13,3X,F8.2)') &
   & 'Jo Global : ',IJOTOT,ZJOTOT,ZJOTOT/IJOTOT  
ELSE
  WRITE(NULOUT,'(8X,A,2x,I10,3X,G27.13,3X,A8)') &
   & 'Jo Global : ',IJOTOT,ZJOTOT,'********'  
ENDIF
DIAG_4DVAR%NOBS=IJOTOT
IF (MYPROC == 1) THEN
  IULTMP=RESERVE_LUN()
  OPEN(UNIT=IULTMP,FILE='diagvar.txt')
  WRITE(IULTMP,'(F20.5,I10,I2,5F20.8)') DIAG_4DVAR%CONDNUM,DIAG_4DVAR%NOBS,DIAG_4DVAR%NCOST, &
 &          DIAG_4DVAR%JO,DIAG_4DVAR%JB,DIAG_4DVAR%JC,DIAG_4DVAR%JQ,DIAG_4DVAR%JP 
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF
WRITE(NULOUT,*) &
 & ' ==========================================================================='  
WRITE(NULOUT,*)
WRITE(NULOUT,*) ' End of JO-table (JOT)'

IF (LSCREEN) THEN

  WRITE(NULOUT,*)
  WRITE(NULOUT,*) &
   & ' Observation usage summary ' 
  WRITE(NULOUT,*) &
   & '====================================================================='//&
   & '===================='

  DO JOTP=1,NMXOTP

    LLEMPTY = .TRUE.
    DO JCTP=1,JOT(JOTP)%SIZE
      IF(ANY(JOT(JOTP)%JOST(JCTP)%COUNT(:,:) /= 0)) THEN
        LLEMPTY = .FALSE.
      ENDIF
    ENDDO
    IF (LLEMPTY) CYCLE

    WRITE(NULOUT,*)
    WRITE(NULOUT,'(8X,A,I5,A,A32)') &
     & 'Obstype ',JOTP,' === ',JOT(JOTP)%NAME  
    WRITE(NULOUT,'(8X,A)') &
     & '--------------------------------------------------' 
    WRITE(NULOUT,'(2A)') &
     & '                                                         datum_status %       ',&
     & '       datum_event1 %    (rounded UP to nearest integer, see key below)'
    WRITE(NULOUT,'(A,32I4)') &
     & 'Codetype                         Variable      DataCount    Activ  Pass   Rej Black   ',&
     & IEV  

    DO JCTP=1,JOT(JOTP)%SIZE
      IF(ANY(JOT(JOTP)%JOST(JCTP)%COUNT(:,:) /= 0)) THEN
        WRITE(NULOUT,*)
      ENDIF
      DO JVAR=1,JPXVAR
        ICOUNT  = SUM(JOT(JOTP)%JOST(JCTP)%COUNT(JVAR,:))
        IF(ICOUNT /= 0) THEN
          DO ISTAT = 1, JPST
            ZSTATUS(ISTAT) = 100.0_JPRB * REAL(JOT(JOTP)%JOST(JCTP)%STATUS(JVAR,ISTAT),JPRB) &
                         & / REAL(ICOUNT,JPRB)
          ENDDO
          DO ISTAT = 1, NODEV1
            ZEVENT1(ISTAT) = 100.0_JPRB * REAL(JOT(JOTP)%JOST(JCTP)%EVENT1(JVAR,ISTAT),JPRB) &
                         & / REAL(ICOUNT,JPRB)
          ENDDO
          WRITE(NULOUT,'(I4,X,A30,X,A10,I10,3X,4F6.1,3X,32I4)') &
           & JOT(JOTP)%JOST(JCTP)%CODETYPE, JOT(JOTP)%JOST(JCTP)%SNAME, &
           & CVAR_NAME(JVAR),ICOUNT,ZSTATUS,CEILING(ZEVENT1)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  WRITE(NULOUT,*)

  WRITE(NULOUT,*) &
   & ' ==========================================================================='  
  WRITE(NULOUT,*) 'datum_event1 key'
  WRITE(NULOUT,*)
  DO ISTAT = 1,NODEV1
    WRITE(NULOUT,*) CH1EVENT(ISTAT)
  ENDDO
  WRITE(NULOUT,*) &
   & ' ==========================================================================='  
  WRITE(NULOUT,*)
  WRITE(NULOUT,*) ' End of observation usage summary'
  WRITE(NULOUT,*)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PRTJO',1,ZHOOK_HANDLE)
END SUBROUTINE PRTJO
