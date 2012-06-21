SUBROUTINE LAIDDIOBSAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PCLA,PDLO,KL0,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAIDDIAD-  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations (adjoint)

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                        ,KFLDN,KFLDX
!                        ,PCLA,PDLO,KL0
!                        ,PXSL,PXF)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          PXF     - interpolated variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by SLINTAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        D. Vasiljevic

!     Modifications.
!     --------------
!        Original : 20/05/92
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPLDSW , ONLY : LOPT_SCALAR

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,0:3,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXF(KPROMB,KFLEV) 
!     INPUT:
!     OUTPUT:
INTEGER(KIND=JPIM) :: IP01, IP02, IP10, IP11, IP12, IP13, IP20,&
 & IP21, IP22, IP23, IP31, IP32, JLEV, JROF  

REAL(KIND=JPRB) :: PD, ZCLA2, ZCLA3, ZCLA4, ZDLO, ZDLO1, ZDLO2,&
 & ZDLO3, ZVALLO, ZVALLO1, ZVALLO2, ZVALLO3  

REAL(KIND=JPRB) :: FCLO1
REAL(KIND=JPRB) :: FCLO2
REAL(KIND=JPRB) :: FCLO3
REAL(KIND=JPRB) :: FCLO4

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     FUNCTIONS:
FCLO1(PD)=-PD*(PD-1.0_JPRB)*(PD-2.0_JPRB)*Z6_R
FCLO2(PD)= 0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)*(PD-1.0_JPRB)
FCLO3(PD)=-0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)* PD
FCLO4(PD)=PD*(PD-1.0_JPRB)*(PD+1.0_JPRB)*Z6_R

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAIDDIOBSAD',0,ZHOOK_HANDLE)
IF(LOPT_SCALAR)THEN

  DO JLEV=1,KFLEV
!DIR$ IVDEP
!OCL NOVREC
    DO JROF=KSTART,KPROF

      ZCLA2 =PCLA(JROF,2)
      ZCLA3 =PCLA(JROF,3)
      ZCLA4 =PCLA(JROF,4)

      ZDLO  =PDLO(JROF,0)
      ZDLO1 =PDLO(JROF,1)
      ZDLO2 =PDLO(JROF,2)
      ZDLO3 =PDLO(JROF,3)

!     interpolation.

      ZVALLO  = PXF(JROF,JLEV)*(1-ZCLA2-ZCLA3-ZCLA4)
      ZVALLO1 = PXF(JROF,JLEV)*ZCLA2
      ZVALLO2 = PXF(JROF,JLEV)*ZCLA3
      ZVALLO3 = PXF(JROF,JLEV)*ZCLA4

      IP31 = KL0(JROF,3,1)+(JLEV-1)*KPROMA
      IP32 = KL0(JROF,3,2)+(JLEV-1)*KPROMA
      IP20 = KL0(JROF,2,0)+(JLEV-1)*KPROMA
      IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
      IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA
      IP23 = KL0(JROF,2,3)+(JLEV-1)*KPROMA
      IP10 = KL0(JROF,1,0)+(JLEV-1)*KPROMA
      IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
      IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
      IP13 = KL0(JROF,1,3)+(JLEV-1)*KPROMA
      IP01 = KL0(JROF,0,1)+(JLEV-1)*KPROMA
      IP02 = KL0(JROF,0,2)+(JLEV-1)*KPROMA

      PXSL(IP31) = PXSL(IP31) + ZVALLO3*(1-ZDLO3)
      PXSL(IP32) = PXSL(IP32) + ZVALLO3*ZDLO3

      PXSL(IP20) = PXSL(IP20) +&
       & ZVALLO2*(1-FCLO2(ZDLO2)&
       & -FCLO3(ZDLO2)&
       & -FCLO4(ZDLO2))  
      PXSL(IP21) = PXSL(IP21) + ZVALLO2*FCLO2(ZDLO2)
      PXSL(IP22) = PXSL(IP22) + ZVALLO2*FCLO3(ZDLO2)
      PXSL(IP23) = PXSL(IP23) + ZVALLO2*FCLO4(ZDLO2)
  
      PXSL(IP10) = PXSL(IP10) +&
       & ZVALLO1*(1-FCLO2(ZDLO1)&
       & -FCLO3(ZDLO1)&
       & -FCLO4(ZDLO1))  
      PXSL(IP11) = PXSL(IP11) + ZVALLO1*FCLO2(ZDLO1)
      PXSL(IP12) = PXSL(IP12) + ZVALLO1*FCLO3(ZDLO1)
      PXSL(IP13) = PXSL(IP13) + ZVALLO1*FCLO4(ZDLO1)
  
      PXSL(IP01) = PXSL(IP01) + ZVALLO*(1-ZDLO)
      PXSL(IP02) = PXSL(IP02) + ZVALLO*ZDLO

    ENDDO
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
!DIR$ IVDEP
!OCL NOVREC
    DO JLEV=1,KFLEV

      ZCLA2 =PCLA(JROF,2)
      ZCLA3 =PCLA(JROF,3)
      ZCLA4 =PCLA(JROF,4)

      ZDLO  =PDLO(JROF,0)
      ZDLO1 =PDLO(JROF,1)
      ZDLO2 =PDLO(JROF,2)
      ZDLO3 =PDLO(JROF,3)

!     interpolation.

      ZVALLO  = PXF(JROF,JLEV)*(1-ZCLA2-ZCLA3-ZCLA4)
      ZVALLO1 = PXF(JROF,JLEV)*ZCLA2
      ZVALLO2 = PXF(JROF,JLEV)*ZCLA3
      ZVALLO3 = PXF(JROF,JLEV)*ZCLA4

      IP31 = KL0(JROF,3,1)+(JLEV-1)*KPROMA
      IP32 = KL0(JROF,3,2)+(JLEV-1)*KPROMA
      IP20 = KL0(JROF,2,0)+(JLEV-1)*KPROMA
      IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
      IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA
      IP23 = KL0(JROF,2,3)+(JLEV-1)*KPROMA
      IP10 = KL0(JROF,1,0)+(JLEV-1)*KPROMA
      IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
      IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
      IP13 = KL0(JROF,1,3)+(JLEV-1)*KPROMA
      IP01 = KL0(JROF,0,1)+(JLEV-1)*KPROMA
      IP02 = KL0(JROF,0,2)+(JLEV-1)*KPROMA

      PXSL(IP31) = PXSL(IP31) + ZVALLO3*(1-ZDLO3)
      PXSL(IP32) = PXSL(IP32) + ZVALLO3*ZDLO3

      PXSL(IP20) = PXSL(IP20) +&
       & ZVALLO2*(1-FCLO2(ZDLO2)&
       & -FCLO3(ZDLO2)&
       & -FCLO4(ZDLO2))  
      PXSL(IP21) = PXSL(IP21) + ZVALLO2*FCLO2(ZDLO2)
      PXSL(IP22) = PXSL(IP22) + ZVALLO2*FCLO3(ZDLO2)
      PXSL(IP23) = PXSL(IP23) + ZVALLO2*FCLO4(ZDLO2)
  
      PXSL(IP10) = PXSL(IP10) +&
       & ZVALLO1*(1-FCLO2(ZDLO1)&
       & -FCLO3(ZDLO1)&
       & -FCLO4(ZDLO1))  
      PXSL(IP11) = PXSL(IP11) + ZVALLO1*FCLO2(ZDLO1)
      PXSL(IP12) = PXSL(IP12) + ZVALLO1*FCLO3(ZDLO1)
      PXSL(IP13) = PXSL(IP13) + ZVALLO1*FCLO4(ZDLO1)
  
      PXSL(IP01) = PXSL(IP01) + ZVALLO*(1-ZDLO)
      PXSL(IP02) = PXSL(IP02) + ZVALLO*ZDLO

    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('LAIDDIOBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDIOBSAD

