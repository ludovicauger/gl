      SUBROUTINE ZERO(PA,KLEN,KJUMP,KNO)

!**** *ZERO* - Set part of array to zero


!     Purpose.
!     --------
!        To set KNO blocks of KLEN words of array PA to zero with jump
!        KJUMP between blocks.

!**   Interface.
!     ----------
!        *CALL* *ZERO(PA,KLEN,KJUMP,KNO)

!        Explicit arguments :  PA - array to be zeroed
!        --------------------  KLEN - number of words in blocks
!                              KJUMP - jump between blocks
!                              KNO - number of blocks

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-10
!        M.Hamrud : 95-12-12 Cleaning
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL (L)

      REAL PA(KLEN+(KNO-1)*KJUMP)

!*       1.    SET BLOCKS TO 0.
!              ----------------

      IF(KLEN.GE.KNO)THEN
        DO J2=0,KNO-1
          DO J1=1,KLEN
            PA(J1+J2*KJUMP) = 0.0
          ENDDO
        ENDDO  
      ELSE
        DO J1=1,KLEN
          DO J2=0,KNO-1
            PA(J1+J2*KJUMP) = 0.0
          ENDDO
        ENDDO  
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ZERO


