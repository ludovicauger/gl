SUBROUTINE TRWVTOF(PSPEC,KFLDG,PSPECG,KFLDL,KFLDD,KFLDOFF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,NPRINTLEV
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2G  ,NSPEC2
USE YOMMP    , ONLY : MYPROC   ,MYSETW   ,MYSETV   ,NPRCIDS
USE YOMMPG   , ONLY : NPOSSP
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE

#ifdef DOC

!**** *TRWVTOF*  - TRANSPOSE A WAVE-DISTRIBUTED SET OF FIELDS 
!                  TO A FIELD-DISTRIBUTED SET OF SPECTRA

!     PURPOSE.
!     --------
!        To communicate a set of global spectral fields from W-set processors
!        to the processors in charge of global work prior to writing out fields 
!        (usually : packing).
!        The distribution per fields of global spectra is CONTIGUS among
!        a subset of processors. 

!**   INTERFACE.
!     ----------
!       *CALL* *TRWVTOF*

!        EXPLICIT ARGUMENTS
!        ------------------
!          PSPEC   : wave-distributed fields
!          KFLDG   : total number of fields in the input spectral array
!          PSPECG  : field-distributed spectra
!          KFLDL   : local number of fields in the output spectral array
!          KFLDD   : number of field in each processor in output
!          KFLDOFF : fields offset after distribution of fields among processors.

!        IMPLICIT ARGUMENTS
!        ------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-02-05
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!     --------------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLDG, KFLDL, KFLDD(NPROC), KFLDOFF(NPROC)
REAL_B,    INTENT(IN)  :: PSPEC(KFLDG,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPECG(NSPEC2G,KFLDL)

!     IFLDA      : absolute pointer of the first field to be sent/received 
!     ZBUF       : message
!     LLWAITRECV : .TRUE. if I wait for a message from processor JROC 
!     LLGDONE    : .TRUE. when all messages have been received.
!     LLEXIST    : .TRUE. if the requested message is available
!     LLWAIT     : .FALSE. in order not to wait until the requested message is available

LOGICAL LLEXIST, LLGDONE, LLWAIT, LLWAITRECV(NPROC)
REAL_B, ALLOCATABLE :: ZBUF(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDA, ILEN, IND, IPROC, IRCV,&
             &ISENDER, ISETV, ISND, ISPEC2, ITAG, ITAGR, &
             &JFLD, JNM, JROC, JSETW, JSP

!     ------------------------------------------------------------------


!*    1. SEND SPECTRAL DATA TO "IO" PROCESSORS
!        -------------------------------------

IF (MYSETV == 1.AND.MYSETW <= NPRTRW.AND.NSPEC2 > 0) THEN

  DO JROC=1,NPROC
    IF (KFLDD(JROC) > 0) THEN
      IF (JROC == MYPROC) THEN
        IF (KFLDD(MYPROC) == KFLDL) THEN
          DO JFLD=1,KFLDD(MYPROC)
            IFLDA=KFLDOFF(MYPROC)+JFLD
            IND=0
            DO JSP=NPOSSP(MYSETW),NPOSSP(MYSETW+1)-1
              IND=IND+1
              PSPECG(JSP,JFLD)=PSPEC(IFLDA,IND)
            ENDDO
          ENDDO
        ELSE
          CALL ABOR1('TRWVTOF : INTERNAL ERROR ON KFLDL')
        ENDIF
      ELSE
        ALLOCATE(ZBUF(NSPEC2,KFLDD(JROC)))
        DO JFLD=1,KFLDD(JROC)
          IFLDA=KFLDOFF(JROC)+JFLD
          DO JNM=1,NSPEC2
            ZBUF(JNM,JFLD)=PSPEC(IFLDA,JNM)
          ENDDO
        ENDDO
        ITAG=MTAGDISTSP+MYPROC
        ILEN=NSPEC2*KFLDD(JROC)
        ISND=JROC
        CALL MPL_SEND(ZBUF(1:ILEN,1),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='TRWVTOF:')
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'TRWVTOF : send spectral field to ',&
           &JROC,' with tag ',ITAG
        ENDIF
        DEALLOCATE(ZBUF)
      ENDIF
    ENDIF
  ENDDO

ENDIF


!*     2. "IO" PROCESSORS RECEIVE DATA
!         ----------------------------

IF (KFLDL > 0) THEN

  LLWAITRECV(:)=.TRUE. ; LLWAITRECV(MYPROC)=.FALSE.
  LLGDONE= .FALSE.
  LLWAIT = .FALSE.
  ISETV=1
  DO WHILE (.NOT.LLGDONE)
    LLGDONE=.TRUE.
    DO JSETW=1,NPRTRW
      CALL SET2PE(IPROC,0,0,JSETW,ISETV)
      ISPEC2=NPOSSP(JSETW+1)-NPOSSP(JSETW)
      IF (ISPEC2 > 0.AND.LLWAITRECV(IPROC)) THEN
        IRCV = IPROC
        ITAG = MTAGDISTSP + IRCV
        CALL MPL_PROBE(KSOURCE=IRCV,KTAG=ITAG,LDWAIT=LLWAIT, &
          & LDFLAG=LLEXIST,CDSTRING='TRWVTOF:')
        IF (LLEXIST) THEN
          ALLOCATE(ZBUF(ISPEC2,KFLDL))
          ILEN=ISPEC2*KFLDL
          CALL MPL_RECV(ZBUF(1:ILEN,1),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
           & KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='TRWVTOF:')
          LLWAITRECV(IPROC)=.FALSE.
          IF (NPRINTLEV == 2) THEN
            WRITE(NULOUT,*) 'TRWVTOF : recv spectral field from ',&
             &ISENDER,' with tag ',ITAGR
          ENDIF
          DO JFLD=1,KFLDL
            IND=0
            DO JSP=NPOSSP(JSETW),NPOSSP(JSETW+1)-1
              IND=IND+1
              PSPECG(JSP,JFLD)=ZBUF(IND,JFLD)
            ENDDO
          ENDDO
          DEALLOCATE(ZBUF)
        ELSE
          LLGDONE=.FALSE.
        ENDIF
      ENDIF
    ENDDO

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TRWVTOF
