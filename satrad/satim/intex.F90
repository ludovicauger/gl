SUBROUTINE INTEX    &
  (klevi, klevf, presi, presf, veci, vecf)

!
! History:
! Version   Date        Comment
! -------   ----        -------
! 1         09/2002     ECMWF

USE PARKIND1  ,ONLY : JPIM     ,JPRB

 IMPLICIT NONE

!
! Subroutine arguments
!
 INTEGER(KIND=JPIM), INTENT(in) :: klevi      ! number of levels of the initial grid
 INTEGER(KIND=JPIM), INTENT(in) :: klevf      ! number of levels of the final grid
!
 REAL(KIND=JPRB), INTENT(in), DIMENSION(klevi)             :: presi  ! initial grid
 REAL(KIND=JPRB), INTENT(in), DIMENSION(klevf)             :: presf  ! final grid
!
 REAL(KIND=JPRB), INTENT(in), DIMENSION(klevi)  :: veci ! initial vec array
 REAL(KIND=JPRB), INTENT(out), DIMENSION(klevf) :: vecf ! final vec array
!
! Local scalars :
!
 INTEGER(KIND=JPIM) :: jki, jkf
 REAL(KIND=JPRB)    :: slope, t1, t2, p1, p2, lp1, lp2
 REAL(KIND=JPRB), DIMENSION(klevi)  :: lpresi
 REAL(KIND=JPRB), DIMENSION(klevf)  :: lpresf
!

 vecf(:) = -1000.
 lpresi(:) = LOG( presi(:) )
 lpresf(:) = LOG( presf(:) )

 DO jkf = 1,klevf
   DO jki = 1,klevi-1
     p1 = presi(jki)
     p2 = presi(jki+1)
     lp1 = lpresi(jki)
     lp2 = lpresi(jki+1)
       IF (presf(jkf) >= p1 .AND. presf(jkf) < p2) THEN
         t1 = veci(jki)
         t2 = veci(jki+1)
         slope = (t1-t2)/(lp1-lp2)
         IF (t2 == 0.) slope = 0.
         vecf(jkf) = t1 + slope*(lpresf(jkf)-lp1)
!
       ELSE IF (jki == 1 .AND. presf(jkf) < p1) THEN
         vecf(jkf) = veci(jki)
       ELSE IF (jki == (klevi-1) .AND. vecf(jkf) == -1000. ) THEN
         vecf(jkf) = veci(klevi)
       END IF
   END DO
 END DO

 RETURN
END SUBROUTINE intex
