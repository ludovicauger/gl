SUBROUTINE ACADLAP

!**** *ACADLAP * - Routine to initialize the Laplace space working common
!                           for ALADIN
!     Purpose.
!     --------
!           Initialize COMMON YEMLAP , initialize pointer arrays.

!**   Interface.
!     ----------
!        *CALL* *ACADLAP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :use glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :use glkind, only: jpim,jprb
!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Brozkova *LACE*  after SUELAP                                 

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

!   #include "tsmbkind.h"

USE glkind
USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPEC2G  ,NSEFRE
USE YOMLAP   , ONLY : NSPINDX  ,NSPINDXG ,NSPNSUM  
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,NCPLM    ,NCPL2N   ,&
            &NCPL4N   ,NCPLN    ,&
            &NESM0    ,NESM0G   ,NPME     ,NPNE  
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


INTEGER(KIND=JPIM) :: IKNTMP(0:NMSMAX),IKMTMP(0:NSMAX)

!     LOCAL INTEGER(KIND=jpim) SCALARS
INTEGER(KIND=JPIM) :: I, IC, ICONF, IEWR, IM, ISEFRE, JJ, JJP, JM, JMLOC, JN

!      -----------------------------------------------------------------

!*       1.    Initialize Laplace space positioning.
!              -------------------------------------


CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)

DO JM=0,NMSMAX
  NCPLM (JM) = 1*(IKNTMP(JM)+1)
  NCPL2M(JM) = 2*(IKNTMP(JM)+1)
  NCPL4M(JM) = 4*(IKNTMP(JM)+1)
ENDDO
NESM0G(0)=1
NESM0(0)=1
NPME(0)=1
DO JM=1,NMSMAX
  NESM0G(JM)=NESM0G(JM-1)+NCPL4M(JM-1)
  NESM0(JM)=NESM0(JM-1)+NCPL4M(JM-1)
  NPME  (JM)=NCPLM (JM-1)+NPME  (JM-1)
ENDDO

DO JN=0,NSMAX
  NCPLN (JN) = 1*(IKMTMP(JN)+1)
  NCPL2N(JN) = 2*(IKMTMP(JN)+1)
  NCPL4N(JN) = 4*(IKMTMP(JN)+1)
ENDDO
NPNE(0)=1
DO JN=1,NSMAX
  NPNE(JN)=NCPLN(JN-1)+NPNE(JN-1)
ENDDO

  WRITE(UNIT=NULOUT,FMT='('' NCPL2M,NCPLM'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLM
  WRITE(UNIT=NULOUT,FMT='('' NCPL2N,NCPLN'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2N
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLN
  WRITE(UNIT=NULOUT,FMT='(''    NPME    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')NPME
  WRITE(UNIT=NULOUT,FMT='(''    NPNE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')NPNE
  WRITE(UNIT=NULOUT,FMT='('' NESM0G'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I4))')NESM0G
  WRITE(UNIT=NULOUT,FMT='('' NCPL4M,NESM0'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL4M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I4))')NESM0

!      -----------------------------------------------------------------


!*       3.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------


ALLOCATE(NSPNSUM(0:NSMAX))
WRITE(NULOUT,9) 'NSPNSUM  ',SIZE(NSPNSUM  ),SHAPE(NSPNSUM  )
ALLOCATE(NSPINDXG(NSEFRE))
WRITE(NULOUT,9) 'NSPINDXG ',SIZE(NSPINDXG ),SHAPE(NSPINDXG )
ALLOCATE(NSPINDX(NSEFRE))
WRITE(NULOUT,9) 'NSPINDX ',SIZE(NSPINDX ),SHAPE(NSPINDX )

I=0
DO JN=0,NSMAX
  DO JM=0,NCPLN(JN)-1
      DO JJP=1,4
        I=I+1
        NSPINDX(I)=NESM0(JM)+4*JN+(JJP-1)
      ENDDO
  ENDDO
  NSPNSUM(JN)=I
ENDDO

  I=0
  DO JN=0,NSMAX
    DO JM=0,NCPLN(JN)-1
      DO JJP=1,4
        I=I+1
        NSPINDXG(I)=NESM0G(JM)+4*JN+(JJP-1)
      ENDDO
    ENDDO
  ENDDO


!  WRITE(UNIT=NULOUT,FMT='(''    NSPINDXG   '')')
!  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDXG(I),I=1,NSPEC2G)
  ISEFRE=NSPNSUM(NSMAX)
!  WRITE(UNIT=NULOUT,FMT='(''    NSPINDX    '')')
!  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDX(I),I=1,ISEFRE)
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ACADLAP
