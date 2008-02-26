SUBROUTINE SPCMASCOR( &
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KSTA,KEND,LDONEM, &
 ! --- INOUT -----------------------------------------------------------------
 & PSPSPG)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETW   ,NPROCM   ,NPSP
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NSTART  
USE YOMCT3   , ONLY : NSTEP
USE YOMMASS  , ONLY : XMSPT0   ,GMASSI   ,GMASS0   ,GMASS9   ,&
 & LMASCOR  ,LMASPRT  

#ifdef DOC

!**** *SPCMASCOR* - MASS CORRECTION IN SPECTRAL SPACE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCMASCOR(..)

!        Explicit arguments :
!        -------------------- 
!        * INPUT
!          CDCONF  - configuration (see doc.)
!          KM      - Zonal wavenumber 
!          KSTA    - First column processed
!          KEND    - Last column processed
!          LDONEM  - T if only one m if processed
!        * INPUT/OUTPUT:
!          PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad (after old part 0.5 of SPCSI, with cleanings)

!     Modifications.
!     --------------
!        Original : 09-Dec-2004
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDONEM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(:) 

!     ------------------------------------------------------------------

LOGICAL :: LL3D, LLDO, LLMASCOR
REAL(KIND=JPRB) :: ZZSPSPG(KSTA:KEND)
REAL(KIND=JPRB) :: ZLNRAT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCMASCOR',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------


LL3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 302.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LLDO=((LDONEM.AND.KM == 0.AND.NPSP == 1).OR. &
 & (.NOT.LDONEM.AND.MYSETW == NPROCM(0).AND.NPSP == 1))
LLMASCOR=LMASCOR.AND.LL3D.AND.(CDCONF == 'A'.OR.CDCONF == 'I').AND.LLDO

!     ------------------------------------------------------------------

!*       1.    GLOBAL MASS CORRECTION.
!              -----------------------

IF(LLMASCOR) THEN

  ! * Do mass correction for distributed memory on appropriate processor.

  ! * To avoid interface blocks we copy data to local arrays:
  ZZSPSPG(KSTA:KEND)=PSPSPG(KSTA:KEND)

  ! * ln(ps) : copy from XMSPT0=grid point average
  GMASS0=XMSPT0

  IF (NSTEP == NSTART) THEN
    ! * preserve mass at start of run.
    GMASSI=GMASS0
    GMASS9=GMASS0
  ELSEIF (GMASSI == 0.0_JPRB) THEN
    ! * no mass information saved across last restart.
    !   set 'initial' mass to current restart value.
    GMASSI=GMASS0
    GMASS9=GMASS0
  ENDIF

  IF (LMASPRT) THEN
    WRITE(NULOUT,*) ' '
    WRITE(NULOUT,*) '*** SPCMASCOR at step ',NSTEP,' *** START ***'
    WRITE(NULOUT,*) '   Initial mass = ',GMASSI
    WRITE(NULOUT,*) '   Timelag mass = ',GMASS9
    WRITE(NULOUT,*) '   Current mass = ',GMASS0
    WRITE(NULOUT,*) '   Uncorrected value:'
    WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',PSPSPG(1)
    WRITE(NULOUT,*) '   Equiv.  mass = ',EXP(PSPSPG(1))
    WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',&
     & 'PSPSPG(KSTA) :', PSPSPG(KSTA),&
     & '   KSTA : ',KSTA  
    WRITE(NULOUT,*) '   Equiv.  mass = ',&
     & 'EXP(PSPSPG(KSTA))',EXP(PSPSPG(KSTA))  
  ENDIF

  ! * compute and apply mass correction.
  ZLNRAT=LOG(GMASS9/GMASSI)
  ZZSPSPG(KSTA)=PSPSPG(KSTA)-ZLNRAT

  IF (LMASPRT) THEN
    WRITE(NULOUT,*) '   Corrected value:'
    WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',ZZSPSPG(1)
    WRITE(NULOUT,*) '   Equiv.  mass = ',EXP(ZZSPSPG(1))
    WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',&
     & ' ZZSPSPG(KSTA) : ', ZZSPSPG(KSTA),&
     & '   KSTA : ',KSTA  
    WRITE(NULOUT,*) '   Equiv.  mass = ',&
     & ' EXP(ZZSPSPG(KSTA)) : ',EXP(ZZSPSPG(KSTA))  
    WRITE(NULOUT,*)'*** SPCMASCOR at step ',NSTEP,' ***  END  ***'
  ENDIF

  ! * update time-lagged mass.
  GMASS9=GMASS0

  ! * Transfer the result in PSPSPG:
  PSPSPG(KSTA:KEND)=ZZSPSPG(KSTA:KEND)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCMASCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SPCMASCOR
