!     ######spl
      FUNCTION fery(w)


      IMPLICIT NONE

C input:
      REAL w 

C function value:
      REAL fery
C_______________________________________________________________________

      IF (w .LT. 250.) THEN
          fery = 1.
C outside the ery spectrum range
      ELSEIF ((w .GE. 250.) .AND. (w .LT. 298)) THEN
          fery = 1.
      ELSEIF ((w .GE. 298.) .AND. (w .LT. 328.)) THEN
          fery = 10.**( 0.094*(298.-w) )
      ELSEIF ((w .GE. 328.) .AND. (w .LT. 400.)) THEN
          fery = 10.**( 0.015*(139.-w) )
      ELSE
         fery = 1.E-36
C outside the ery spectrum range
      ENDIF

C_______________________________________________________________________

      RETURN
      END
