SUBROUTINE EDIGFILAD(KSTEP, KDIGLST, PSPA3, PSPA2, PSPA1, LDIAB)

#ifdef DOC

!     PURPOSE
!     -------
!      Adjoint of EDIGFIL used to compute the gradient of Jc-DFI

!     INTERFACE
!     ---------
!        *CALL* EDIGFILAD(...)*

!     EXPLICIT ARGUMENTS
!     ------------------
!        KSTEP: actual timestep
!        KDIGLST: number of integration steps in one direction
!        PDSPA3...: QNORM *B_n
!        LDIAB: .TRUE. (kept

!     IMPLICIT ARGUMENTS : none
!     ------------------

!     EXTERNALS:
!     ----------
!        ADD2SPA3

!     REFERENCE
!     ---------
!            ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!       P. Gauthier GMAP/CNRM

!     MODIFICATIONS
!     -------------
!         Original: 1999-01-12
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   
USE YOMVAR   , ONLY : LUSEJCDFI
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMSP    , ONLY : SPA3, SPA2, SPA1

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIGLST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA2(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA1(NFLEVL,2) 
LOGICAL           ,INTENT(IN)    :: LDIAB 
!     Local variables

REAL(KIND=JPRB) :: ZH, ZONE
INTEGER(KIND=JPIM) :: JK, JF, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EDIGFILAD',0,ZHOOK_HANDLE)
IF(.NOT.LUSEJCDFI) THEN
  WRITE(NULOUT,*)' DFI used only for diagnostic purpose',KSTEP &
   & ,' KDIGLST = ', KDIGLST  
  IF (LHOOK) CALL DR_HOOK('EDIGFILAD',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     Actual value of filter weights

IF(KSTEP > KDIGLST) THEN
  ZH = 0.0_JPRB
ELSE
  IF (LDIAB) THEN
    ZH = - HWOPF(KDIGLST+1-KSTEP)
  ELSE
    ZH = - HWOPFA(KDIGLST+1-KSTEP)
  ENDIF
ENDIF
IF(KSTEP == KDIGLST/2) THEN
  ZH = 1.0_JPRB + ZH
ENDIF
!WRITE(NULOUT,*)' EDIGFILAD- No. Time Step: ',KSTEP,' KDIGLST = '&
!     &, KDIGLST,' Weight = ',ZH

!     Add the contribution to SPA3 and SPA2

ZONE = 1.0_JPRB

IF (LELAM) THEN
  DO JK=1,NFLEVL
    SPA1(JK,1) = ZONE*SPA1(JK,1)+ ZH*PSPA1(JK,1)
    SPA1(JK,2) = ZONE*SPA1(JK,2)+ ZH*PSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      SPA2(J,JF) = ZONE*SPA2(J,JF)+ ZH*PSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

CALL GSTATS(1898,0)
!cjfe pb omp...
DO JF=1,NS3D
!cjfe!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JK)
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      SPA3(JK,J,JF) = ZONE*SPA3(JK,J,JF)+ ZH*PSPA3(JK,J,JF)
    ENDDO
  ENDDO
!cjfe!$OMP END PARALLEL DO
ENDDO
CALL GSTATS(1898,1)

IF (LHOOK) CALL DR_HOOK('EDIGFILAD',1,ZHOOK_HANDLE)
END SUBROUTINE EDIGFILAD
