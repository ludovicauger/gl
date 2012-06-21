SUBROUTINE MAXGPFV(KFLDPTP,PMAX)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,&
 & LMPOFF  
USE YOMDIM   , ONLY : NDGLG    ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
 & NPROMA  
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMDPHY  , ONLY : NGP
USE YOMPHYDS , ONLY : NFLDPTP  ,NMAXGCOD
USE YOMGPPB  , ONLY : GPPBUF
USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB
USE YOMTAG   , ONLY : MTAGDISTGP
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

#ifdef DOC

!**** *MAXGPFV*  - COMPUTE MAXIMUM VALUE OF A GRIDPOINT FIELD

!     PURPOSE.
!     --------
!        EXTRACT A FIELD FROM MODEL WORKFILE OR ARRAY, THEN COMPUTE
!        MAXIMUM VALUE. IF THE FIELD IS NOT FOUND, NOTHING IS DONE.

!**   INTERFACE.
!     ----------
!       *CALL* *MAXGPFV*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLDPTP and PMAX are DM-global.

!        INPUT:
!         KFLDPTP : POINTER OF THE FIELD TO BE EXTRACTED

!        OUTPUT:
!         PMAX    : MAXIMUM VALUE OF EXTRACTED FIELD

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        EXTGPF if not DM, SC2RDG if DM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        Modified : 95-12-18 R. El Khatib (case LRPOLE)
!        Modified by K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - ZREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1, so (IGL1,IGL2) is always
!            (1,NDGLG).
!    R. El Khatib : 99-12-28 remove poles rows
!        Modified : 00-04-24 A.Bogatchev, J.Vivoda, call mpe for nproc>1 only
!        Modified : 00-05-26 E.Sevault introduction of LMPOFF
!        Modified : 00-09-01 D.Dent: convert from MPE to MPL
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib & J-F Estrade : 04-08-03 No comminication if 1 proc only.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDPTP 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMAX 
! * OUTPUT:
REAL(KIND=JPRB) :: ZREAL(NGPTOTG)
REAL(KIND=JPRB) :: ZREALG(NGPTOTG)
REAL(KIND=JPRB) :: ZMAX(1)
REAL(KIND=JPRB),ALLOCATABLE :: ZREALL(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGPP(:,:)

INTEGER(KIND=JPIM) :: IEND, IFLDPTR, IGL1, IGL2, ILEN, ILRECV,&
 & IPCT, IPROC1, IPROCA1, IPROCB1, IRCV, &
 & ISND, IST, ISTAF, ITAG, JA, &
 & JB, JF, JGL, JKGLO, JLON, JROF  

LOGICAL :: LLPROC1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "sc2rdg.h"
END INTERFACE

#include "abor1.intfb.h"
#include "orcvgpf.intfb.h"
#include "osndgpf.intfb.h"
#include "set2pe.intfb.h"
!     ------------------------------------------------------------------

!*    1.  EXTRACT FIELD AND COMPUTE MAXIMUM VALUE
!         ---------------------------------------

IF (LHOOK) CALL DR_HOOK('MAXGPFV',0,ZHOOK_HANDLE)
ISTAF=0
DO JF=1,NMAXGCOD
  IF (NFLDPTP(JF) == KFLDPTP) THEN
    ISTAF=JF
    IFLDPTR=NFLDPTP(ISTAF)
    EXIT
  ENDIF
ENDDO

! * Define "main" processor IPROC1.

IPROCA1=1
IPROCB1=1
CALL SET2PE(IPROC1,IPROCA1,IPROCB1,0,0)
LLPROC1=(MYSETA == IPROCA1).AND.(MYSETB == IPROCB1)

IF (ISTAF == 0) THEN
  WRITE (NULOUT,*) ' MAXGPFV : POINTER ',KFLDPTP, ' IS UNKNOWN'
ELSE

  ALLOCATE(ZREALL(NGPTOTMX))

! * Fetch DM-local data ZREALL in GPPBUF.

  ALLOCATE(ZGPP(NPROMA,NGP))
  DO JKGLO=1,NGPTOT,NPROMA

    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IPCT=1

    CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)

    DO JROF=IST,IEND
      ZREALL(JROF+JKGLO-1)=ZGPP(JROF,IFLDPTR)
    ENDDO

  ENDDO

  DEALLOCATE(ZGPP)

! * Communicate DM-local data ZREALL to the DM-global array 
!   ZREAL in the "main" processor IPROC1.

  CALL OSNDGPF(ZREALL,IPROC1)

  IF (LLPROC1) THEN
    IF (NPROC == 1) THEN
!     NGPTOT=NGPTOTG in this case.
      ZREAL(1:NGPTOTG)=ZREALL(1:NGPTOTG)
    ELSE
      CALL ORCVGPF(ZREALG,ZREALL(1))
      ZREAL(1:NGPTOTG)=ZREALG(1:NGPTOTG)
    ENDIF
  ENDIF

  IF( NPROC > 1 )THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(716,0)
    CALL MPL_BARRIER(CDSTRING='MAXGPFV:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(716,1)
  ENDIF

  DEALLOCATE(ZREALL)

! First and last rows in ZREAL : 
  IGL1=1
  IGL2=NDGLG

  IF (LLPROC1) THEN

!   * Computes the maximum PMAX of field ZREAL in the "main" processor
!     IPROC1 and prints it.

    ILEN=0
    PMAX=ZREAL(ILEN+MAX(NDLUNG,1))

    DO JGL=MAX(NDGUNG,IGL1),MIN(NDGUXG,IGL2)
      DO JLON=MAX(NDLUNG,1),MIN(NDLUXG,NLOENG(JGL))
        PMAX=MAX(PMAX,ZREAL(ILEN+JLON))
      ENDDO
      ILEN=ILEN+NLOENG(JGL)
    ENDDO

    WRITE (NULOUT,*) ' MAXGPFV : POINTER = ',KFLDPTP,' MAX. VALUE = ', PMAX

  ENDIF

! * Communicates PMAX to all other processors if DM.

  IF (.NOT.LMPOFF .AND. NPROC > 1) THEN

!   send PMAX 

    IF( LLPROC1 )THEN
      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS
          CALL SET2PE(ISND,JA,JB,0,0)
          ITAG=MTAGDISTGP
          ZMAX(1)=PMAX
          CALL MPL_SEND(ZMAX,KDEST=NPRCIDS(ISND),KTAG=ITAG, &
           & CDSTRING='MAXGPFV:')  
        ENDDO
      ENDDO
    ENDIF

!   receive PMAX

    ILEN=1
    IRCV=1
    ITAG=MTAGDISTGP
    CALL MPL_RECV(ZMAX,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
     & KOUNT=ILRECV,CDSTRING='MAXGPFV:')  
    IF (ILRECV /= ILEN ) THEN
      CALL ABOR1(' MAXGPFV:ERROR IN MPL_RECV')
    ENDIF

    IF (.NOT.LSYNCSTATS) CALL GSTATS(716,0)
    CALL MPL_BARRIER(CDSTRING='MAXGPFV:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(716,1)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MAXGPFV',1,ZHOOK_HANDLE)
END SUBROUTINE MAXGPFV
