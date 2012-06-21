SUBROUTINE INTRADOV    &
  ( knchpf, knpf, kprof, klevi, klevf, presi, presf, radovi, radovf)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! Description:
! To interpolate the array radov from the RTTOV levels
!   to the model levels
!
! Method:
! Linear interpolation in log(P)
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     
! -------   ----        -------
! 1         03/2001     Original code (F. Chevallier)

 IMPLICIT NONE

!
! Subroutine arguments
!
 INTEGER(KIND=JPIM), INTENT(in) :: knchpf     ! number of output radiances
 INTEGER(KIND=JPIM), INTENT(in) :: knpf       ! number of profiles
 INTEGER(KIND=JPIM), INTENT(in) :: klevi      ! number of levels of the initial grid
 INTEGER(KIND=JPIM), INTENT(in) :: klevf      ! number of levels of the final grid
!
 INTEGER(KIND=JPIM), INTENT(in), DIMENSION(knchpf)         :: kprof  ! profile indices
!
 REAL(KIND=JPRB), INTENT(in), DIMENSION(klevi)             :: presi  ! initial grid
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klevf)        :: presf  ! final grid
!
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knchpf,2*klevi+2) :: radovi ! initial radov array
 REAL(KIND=JPRB), INTENT(out), DIMENSION(knchpf,2*klevf+2) :: radovf ! final radov array
!
! Local scalars :
!
 INTEGER(KIND=JPIM) :: jki, jkf, jl, idp
 REAL(KIND=JPRB)    :: slope, t1, t2, p1, p2, lp1, lp2, lpresf
!
 radovf(1:knchpf,1:2*klevf) = -1000.
 radovf(1:knchpf,2*klevf+1) = radovi(1:knchpf,2*klevi+1)
 radovf(1:knchpf,2*klevf+2) = radovi(1:knchpf,2*klevi+2)

 DO jkf = 1,klevf
   DO jki = 1,klevi-1
     p1 = presi(jki)
     p2 = presi(jki+1)
     lp1 = LOG(p1)
     lp2 = LOG(p2)
     DO jl = 1, knchpf
       idp = kprof(jl)
       IF (presf(idp,jkf) >= p1 .AND. presf(idp,jkf) < p2) THEN
         lpresf = LOG(presf(idp,jkf))
! first part of the array
         t1 = radovi(jl,jki)
         t2 = radovi(jl,jki+1)
         slope = (t1-t2)/(lp1-lp2)
         IF (t2 == 0.) slope = 0.
         radovf(jl,jkf) = t1 + slope*(lpresf-lp1)
! second part of the array
         t1 = radovi(jl,klevi+jki)
         t2 = radovi(jl,klevi+jki+1)
         slope = (t1-t2)/(lp1-lp2)
         IF (t2 == 0.) slope = 0.
         radovf(jl,klevf+jkf) = t1 + slope*(lpresf-lp1)
!
       ELSE IF (jki == 1 .AND. presf(idp,jkf) < p1) THEN
         radovf(jl,jkf) = radovi(jl,jki)
         radovf(jl,jkf+klevf) = radovi(jl,klevi+jki)
       ELSE IF (jki == (klevi-1) .AND. radovf(jl,jkf) == -1000. ) THEN
         radovf(jl,jkf) = radovi(jl,klevi)
         radovf(jl,jkf+klevf) = radovi(jl,2*klevi)
       END IF
     END DO
   END DO
 END DO

 RETURN
 END SUBROUTINE INTRADOV 
