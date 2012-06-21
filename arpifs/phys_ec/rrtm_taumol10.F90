!*******************************************************************************
SUBROUTINE RRTM_TAUMOL10 (KLEV)

!     BAND 10:  1390-1480 cm-1 (low - H2O; high - H2O)

! Modifications
!
!     D Salmond   2000-05-15 speed-up
!     JJMorcrette 2000-05-17 speed-up


#include "tsmbkind.h"

USE PARRRTM  , ONLY : JPLAY  ,JPBAND ,JPGPT  ,JPXSEC ,NG10   ,NGS9
USE YOERRTWN , ONLY : NG     ,NSPA   ,NSPB
USE YOERRTA10, ONLY : ABSA   ,ABSB   ,FRACREFA, FRACREFB, KA      , KB

USE YOERRTATM, ONLY : TAUAERL  ,FAC00 ,FAC01 ,FAC10 ,FAC11   ,&
            &FORFAC  , JP       ,JT    ,JT1   ,ONEMINUS       ,&
            &COLH2O  , COLCO2   ,COLO3 ,COLN2O,COLCH4, COLO2  ,&
            &CO2MULT , LAYTROP  ,LAYSWTCH     ,LAYLOW         ,&
            &PAVEL   , TAVEL    ,PZ    ,TZ    ,TBOUND,NLAYERS ,&
            &SELFFAC , SELFFRAC ,INDSELF,PFRAC,SEMISS,SEMISLW ,&
            &IREFLECT
!  Output
USE YOERRTGD , ONLY : TAU

!  Input
!#include "yoeratm.h"

!      REAL TAUAER(JPLAY)

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV

INTEGER_M :: IND0(JPLAY),IND1(JPLAY)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IG, LAY

!      EQUIVALENCE (TAUAERL(1,10),TAUAER)

!     Compute the optical depth by interpolating in ln(pressure) and 
!     temperature.  

DO LAY = 1, LAYTROP
  IND0(LAY) = ((JP(LAY)-1)*5+(JT(LAY)-1))*NSPA(10) + 1
  IND1(LAY) = (JP(LAY)*5+(JT1(LAY)-1))*NSPA(10) + 1
ENDDO

!-- DS_000515
DO IG = 1, NG10
  DO LAY = 1, LAYTROP
!-- DS_000515
    TAU (NGS9+IG,LAY) = COLH2O(LAY) *&
     &(FAC00(LAY) * ABSA(IND0(LAY)  ,IG) +&
     & FAC10(LAY) * ABSA(IND0(LAY)+1,IG) +&
     & FAC01(LAY) * ABSA(IND1(LAY)  ,IG) +&
     & FAC11(LAY) * ABSA(IND1(LAY)+1,IG)) &
     &+ TAUAERL(LAY,10)
    PFRAC(NGS9+IG,LAY) = FRACREFA(IG)
  ENDDO
ENDDO

DO LAY = LAYTROP+1, KLEV
  IND0(LAY) = ((JP(LAY)-13)*5+(JT(LAY)-1))*NSPB(10) + 1
  IND1(LAY) = ((JP(LAY)-12)*5+(JT1(LAY)-1))*NSPB(10) + 1
ENDDO

!-- JJM_000517
DO IG = 1, NG10
  DO LAY = LAYTROP+1, KLEV
!-- JJM_000517
    TAU (NGS9+IG,LAY) = COLH2O(LAY) *&
     &(FAC00(LAY) * ABSB(IND0(LAY)  ,IG) +&
     & FAC10(LAY) * ABSB(IND0(LAY)+1,IG) +&
     & FAC01(LAY) * ABSB(IND1(LAY)  ,IG) +&
     & FAC11(LAY) * ABSB(IND1(LAY)+1,IG)) &
     &+ TAUAERL(LAY,10)
    PFRAC(NGS9+IG,LAY) = FRACREFB(IG)
  ENDDO
ENDDO

RETURN
END SUBROUTINE RRTM_TAUMOL10
