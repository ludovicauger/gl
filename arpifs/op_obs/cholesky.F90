SUBROUTINE CHOLESKY(CDMODE, PU, PV, KN, PQ)

!
!    This software was developed within the context of 
!    the EUMETSAT Satellite Application Facility on 
!    Numerical Weather Prediction (NWP SAF), under the 
!    Cooperation Agreement dated 25 November 1998, between 
!    EUMETSAT and the Met Office, UK, by one or more partners 
!    within the NWP SAF. The partners in the NWP SAF are 
!    the Met Office, ECMWF, KNMI and MeteoFrance.
! 
!    Copyright 2004, EUMETSAT, All Rights Reserved.
!
! Performs Cholesky decomposition and does one of two things:
!
! 1) Default:
! Solves the Linear equation Uq=V for q where U is a symmetric
! positive definite matrix and v and q are vectors of length N.
!  
! The method follows that in Golub and Van Loan although this is
! pretty standard. 
!
! 2) Multiply V with the Cholesky matrix (for instance used in
! Monte-Carlo type simulations.
! 
! If U is not positive definite this will be detected by the program
! and flagged as an error.  U is assumed to be symmetric as only the
! upper triangle is in fact used.
!
! History:
!   1.0   24Nov99  Program written.  Andrew Collard.
! 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULERR

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KN  
CHARACTER(LEN=5), INTENT(IN)    :: CDMODE
REAL(KIND=JPRB), INTENT(IN)     :: PU(KN,KN)    
REAL(KIND=JPRB), INTENT(IN)     :: PV(KN)
REAL(KIND=JPRB), INTENT(OUT)    :: PQ(KN)      ! This is the result

INTEGER(KIND=JPIM) :: J, I

REAL(KIND=JPRB) :: ZG(KN,KN)   ! The Cholesky Triangle Matrix
REAL(KIND=JPRB) :: ZX(KN)     ! Temporary array used in calculating ZG
                 ! and in forward and backward substituting.
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! 1)   Determine the Cholesky triangle matrix.    

IF (LHOOK) CALL DR_HOOK('CHOLESKY',0,ZHOOK_HANDLE)

DO J = 1,KN
   ZX(J:KN) = PU(J:KN,J)
   IF (J /= 1) THEN
      DO I = 1,J-1
         ZX(J:KN) = ZX(J:KN) - ZG(J,I)*ZG(J:KN,I)
      END DO
   END IF
   IF (ZX(J) <= 0) THEN
      WRITE(NULERR,*) 'PU matrix is not positive definite'
      WRITE(NULERR,*) 'PU matrix has dimension ',KN
      WRITE(NULERR,*) '**************'
      WRITE(NULERR,*) PU
      WRITE(NULERR,*) '**************'
      CALL ABOR1('CHOLESKY: PU matrix is not positive definite')
   END IF
   ZG(J:KN,J) = ZX(J:KN)/SQRT(ZX(J))
END DO

! 2) Perform calculations

SELECT CASE (TRIM(CDMODE))

  ! 2.1  Multiply PV with Cholesky triangle matrix
  CASE("mult")

    DO J =1, KN
      PQ(j) = DOT_PRODUCT(ZG(J,1:J),PV(1:J))
    END DO
   
  ! 2.2 Use Cholesky matrix to solve for PQ in PU * PQ = PV
  CASE DEFAULT

    ! Solve Gx=v for x by forward substitution 

    ZX=PV
    ZX(1)=ZX(1)/ZG(1,1)
    DO J = 2,KN
      ZX(J) = (ZX(J) - DOT_PRODUCT(ZG(J,1:J-1),ZX(1:J-1)))/ZG(J,J)
    END DO

    ! Solve G^T.q=x for q by backward substitution 

    PQ=ZX
    PQ(KN)=PQ(KN)/ZG(KN,KN)
    DO J = KN-1, 1, -1 
      PQ(J) = (PQ(J) - DOT_PRODUCT(ZG(J+1:KN,J),PQ(J+1:KN)))/ZG(J,J)
    END DO
END SELECT

IF (LHOOK) CALL DR_HOOK('CHOLESKY',1,ZHOOK_HANDLE)

END SUBROUTINE CHOLESKY
