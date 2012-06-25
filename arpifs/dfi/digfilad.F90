SUBROUTINE DIGFILAD(KSTEP, KDIGLST, PSPA3, PSPA2, PSPA1, LDIAB)

!     PURPOSE
!     -------
!      Adjoint of DIGFIL used to compute the gradient of Jc-DFI

!     INTERFACE
!     ---------
!        *CALL* DIGFILAD(...)*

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
!        P. Termonia : 15-Dec-2008 modifs for SSDFI + cleanings
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   ,HWF0     ,HWFA0
USE YOMVAR   , ONLY : LUSEJCDFI
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMSP    , ONLY : SPA3, SPA2, SPA1

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIGLST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA2(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA1(NFLEVL,2) 
LOGICAL           ,INTENT(IN)    :: LDIAB 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZH(NSPEC2), ZHAV, ZONE
INTEGER(KIND=JPIM) :: JK, JF, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIGFILAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(.NOT.LUSEJCDFI) THEN

  WRITE(NULOUT,*)' DFI used only for diagnostic purpose',KSTEP &
   & ,' KDIGLST = ', KDIGLST  

ELSE

  !     Actual value of filter weights

  IF(KSTEP > KDIGLST) THEN
    ZH(1:NSPEC2) = 0.0_JPRB
    ZHAV = 0.0_JPRB
  ELSE
    IF (LDIAB) THEN
      ZH(1:NSPEC2) = - HWOPF(1:NSPEC2,KDIGLST+1-KSTEP)
      ZHAV = - HWF0(KDIGLST+1-KSTEP)
    ELSE
      ZH(1:NSPEC2) = - HWOPFA(1:NSPEC2,KDIGLST+1-KSTEP)
      ZHAV = - HWFA0(KDIGLST+1-KSTEP)
    ENDIF
  ENDIF
  IF(KSTEP == KDIGLST/2) THEN
    DO J=1,NSPEC2
      ZH(J) = 1.0_JPRB + ZH(J)
    ENDDO
    ZHAV = 1.0_JPRB + ZHAV
  ENDIF
  !WRITE(NULOUT,*)' DIGFILAD- No. Time Step: ',KSTEP,' KDIGLST = '&
  !     &, KDIGLST,' Weight = ',ZH

  !     Add the contribution to SPA3 and SPA2

  ZONE = 1.0_JPRB

  IF (LELAM) THEN
    DO JK=1,NFLEVL
      SPA1(JK,1) = ZONE*SPA1(JK,1)+ ZHAV*PSPA1(JK,1)
      SPA1(JK,2) = ZONE*SPA1(JK,2)+ ZHAV*PSPA1(JK,2)
    ENDDO
  ENDIF

  IF (MYSETV  ==  NBSETSP) THEN
    DO JF=1,NFD2D
      DO J=1,NSPEC2
        SPA2(J,JF) = ZONE*SPA2(J,JF)+ ZH(J)*PSPA2(J,JF)
      ENDDO
    ENDDO
  ENDIF

  CALL GSTATS(1898,0)
  !cjfe pb omp...
  DO JF=1,NS3D
  !cjfe!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JK)
    DO J=1,NSPEC2
      DO JK=1,NFLEVL
        SPA3(JK,J,JF) = ZONE*SPA3(JK,J,JF)+ ZH(J)*PSPA3(JK,J,JF)
      ENDDO
    ENDDO
  !cjfe!$OMP END PARALLEL DO
  ENDDO
  CALL GSTATS(1898,1)

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIGFILAD',1,ZHOOK_HANDLE)
END SUBROUTINE DIGFILAD
