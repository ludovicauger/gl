SUBROUTINE SUMPIOH(KFLG,KPROC,KPRIO,KFLD,KFLDOFF)


#ifdef DOC

!**** *SUMPIOH*  - SET-UP MESSAGE PASSING FOR I/O HANDLINGS

!     PURPOSE.
!     --------
!        To setup in a contigus way the distribution of fields among I/O processors

!**   INTERFACE.
!     ----------
!       *CALL* *SUMPIOH()*

!        EXPLICIT ARGUMENTS
!        ------------------
!           KFLG     : number of fields to distribute
!           KPROC    : total number of processors
!           KPRIO    : number of processors for I/O
!           KFLD     : number of fields for each processor
!           KFLDOFF  : fields offset after distribution among KPRIO procs.

!        IMPLICIT ARGUMENTS
!        ------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-02-02
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLG, KPROC, KPRIO
INTEGER_M, INTENT(OUT) :: KFLD(KPROC), KFLDOFF(KPROC)

!     IPROC  : processor number each field belongs

INTEGER_M :: IPROC(KFLG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF, JROC


!     ------------------------------------------------------------------


!*      1. SETUP CONTIGUS DISTRIBUTION AMONG "I/O" PROCESSORS

DO JF=1,KFLG
  IPROC(JF)=MOD(JF-1,KPRIO)+1
ENDDO
DO JROC=1,KPROC
  KFLD(JROC)=COUNT(IPROC == JROC)
ENDDO
KFLDOFF(1)=0
DO JROC=2,KPROC
  KFLDOFF(JROC)=KFLDOFF(JROC-1)+KFLD(JROC-1)
ENDDO


RETURN
END SUBROUTINE SUMPIOH
