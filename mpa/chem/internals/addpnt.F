!     ######spl
      SUBROUTINE addpnt ( x, y, ld, n, xnew, ynew )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE

C calling parameters

      INTEGER ld, n
      REAL x(ld), y(ld)
      REAL xnew, ynew
      INTEGER ierr

C local variables

      INTEGER insert
      INTEGER i


C initialize error flag

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ADDPNT',0,ZHOOK_HANDLE)
      ierr = 0

C check n<ld to make sure x will hold another point

      IF (n .GE. ld) THEN
         WRITE(0,*) '>>> ERROR (ADDPNT) <<<  Cannot expand array '
         WRITE(0,*) '                        All elements used.'
         STOP
      ENDIF

      insert = 1
      i = 2

C check, whether x is already sorted.
C also, use this loop to find the point at which xnew needs to be inserted
C into vector x, if x is sorted.

 10   CONTINUE
      IF (i .LT. n) THEN
        IF (x(i) .LT. x(i-1)) THEN
           WRITE(0,*) '>>> ERROR (ADDPNT) <<<  x-data must be '//
     >                'in ascending order!'
           STOP
        ELSE
           IF (xnew .GT. x(i)) insert = i + 1
        ENDIF
        i = i+1
        GOTO 10
      ENDIF

C if <xnew,ynew> needs to be appended at the end, just do so,
C otherwise, insert <xnew,ynew> at position INSERT

      IF ( xnew .GT. x(n) ) THEN
 
         x(n+1) = xnew
         y(n+1) = ynew
  
      ELSE

C shift all existing points one index up

         DO i = n, insert, -1
           x(i+1) = x(i)
           y(i+1) = y(i)
         ENDDO

C insert new point

         x(insert) = xnew
         y(insert) = ynew
  
      ENDIF

C increase total number of elements in x, y

      n = n+1

      IF (LHOOK) CALL DR_HOOK('ADDPNT',1,ZHOOK_HANDLE)
      END
