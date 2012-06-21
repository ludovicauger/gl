      SUBROUTINE SUGCO0DM

!**** *SUGCO0 * - ROUTINE TO RESET TO 0 THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        RESET YOMGCO ARRAY TO 0

!**   INTERFACE.
!     ----------
!        *CALL* *SUGCO0*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        C. DREVETON D'APRES SUGFU0 (25.05.92)
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 96-09-18 by P. Marquet : Unsigned modifs (15R2) of G.
!                                Mosdzynski : (JLON,JGL) -> (JL) loops
!        Modified 97-03-20 by M. Deque (fix of the above modifs)
!        Modified 97-04-29 by J.Ph. Piedelievre (Distributed Memory Version)

!-----------------------------------------------------------------------

      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL

      IMPLICIT LOGICAL (L)
!      ----------------------------------------------------------------

!*       1.    SET YOMGCO TO 0.
!              ---------------

      FCHAS=0.
      FRSOS=0.
      FHUMS=0.
      FCHLL=0.
      FCHLN=0.
      FCHSS=0.

      STRSU=0.
      STRSV=0.
      RUIST=0.
      FHUML=0.
      FHUMN=0.
      FRLDS=0.
      QWPRO=0.
      TMAX2=-1000.
      TMIN2=1000.
      HSNOW=0.
      TSUR2=0.
      TSTS =0.
      TSFL =0.

      RETURN
      END SUBROUTINE SUGCO0DM
