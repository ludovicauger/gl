SUBROUTINE GATHERGPF(PLOCGP,PGLOBGP,KFLDS,KROOT)

!**** *GATHERGPF* - Gather global gridpoint fields

!     Purpose.
!     --------
!     Gather global gridpoint fields

!**   Interface.
!     ----------
!        *CALL* *GATHERGPF*(...)

!        Explicit arguments : PLOCGP - local gridpoint fields
!        -------------------- PGLOBGP global gridpoint fields (on KROOT)
!                             KFLDS - number of fields
!                             KROOT - master process

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    - MPl_GATHERV - gather 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!       Original : 10-10-02
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC,NPRGPNS  ,NPRGPEW
USE YOMMP    , ONLY : MYPROC,&
 & NSTA     ,NONL    ,NPTRFRSTLAT, NFRSTLAT ,NLSTLAT  
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT, NGPTOTG, NGPTOTL
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCGP(NGPTOT*KFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGLOBGP(NGPTOTG,KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROOT 
REAL(KIND=JPRB)    :: ZRECVBUF(NGPTOTG*KFLDS)
 
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC),IOFFPROC(NPROC+1)
INTEGER(KIND=JPIM) :: JROC,JFLD,JA,JB,JROF,JGL,JLON
INTEGER(KIND=JPIM) :: IA,IB,IDUM1,IDUM2,IGLOFF,IGL1,IGL2,IOFF,ILAST
INTEGER(KIND=JPIM) :: ILEN,ILOFF,IOFFR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "pe2set.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GATHERGPF',0,ZHOOK_HANDLE)
IF(NPROC > 1) THEN

! Prepare for message passing

  IOFFPROC(1) = 0
  DO JROC=1,NPROC
    CALL PE2SET(JROC,IA,IB,IDUM1,IDUM2)
    IRECVCOUNTS(JROC)= NGPTOTL(IA,IB)*KFLDS
    IOFFPROC(JROC+1) = IOFFPROC(JROC)+IRECVCOUNTS(JROC)
  ENDDO
  
! Gather field
  IF (.NOT.LSYNCSTATS) CALL GSTATS(604,0)
  IF(KROOT == -1) THEN
    CALL MPL_ALLGATHERV(PLOCGP,&
     & PRECVBUF=ZRECVBUF,KRECVCOUNTS=IRECVCOUNTS, &
     & CDSTRING='GATHERGPF:')  
  ELSE
    CALL MPL_GATHERV(PLOCGP,KROOT=KROOT,&
     & PRECVBUF=ZRECVBUF,KRECVCOUNTS=IRECVCOUNTS, &
     & CDSTRING='GATHERGPF:')  
  ENDIF
  IF (.NOT.LSYNCSTATS) CALL GSTATS(604,1)

! Unpack recieve buffer

  IF(KROOT == -1 .OR. MYPROC == KROOT) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1428,0)
    DO JFLD=1,KFLDS
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JB,JA,IPROC,IGLOFF,IGL1,IGL2,IOFF,ILAST,JJ,&
!$OMP&ILEN,ILOFF,IOFFR,JGL,JLON)
      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS
          CALL SET2PE(IPROC,JA,JB,0,0)
          IGLOFF = NPTRFRSTLAT(JA)
          IGL1 = NFRSTLAT(JA)
          IGL2 = NLSTLAT(JA)
          IOFF = 0
          IF(JA > 1) THEN
            IF( NLSTLAT(JA-1) == NFRSTLAT(JA) )THEN
              ILAST = NLSTLAT(JA-1)-1
            ELSE
              ILAST = NLSTLAT(JA-1)
            ENDIF
            DO JJ=NFRSTLAT(1),ILAST
              IOFF = IOFF+NLOENG(JJ)
            ENDDO
          ENDIF
          ILEN = 0
          ILOFF = 0
          IOFFR = IOFFPROC(IPROC)+(JFLD-1)*NGPTOTL(JA,JB)
          DO JGL=IGL1,IGL2
            DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
              PGLOBGP(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1,JFLD) &
               & = ZRECVBUF(IOFFR+ILEN+JLON)  
            ENDDO
            ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1428,1)
  ENDIF

ELSE ! If only one PE copy

  IF (.NOT.LSYNCSTATS) CALL GSTATS(1428,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JFLD,JROF,II)
  DO JFLD=1,KFLDS
    DO JROF=1,NGPTOT
      II=NGPTOT*(JFLD-1)+JROF
      PGLOBGP(JROF,JFLD) = PLOCGP(II)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1428,1)
ENDIF
IF (LHOOK) CALL DR_HOOK('GATHERGPF',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE GATHERGPF
