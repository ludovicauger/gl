SUBROUTINE ORCVGPF(PRCV,PFLD,KPARAM,KLEVEL)

!**** *orcvgpf * - Routine to receive a distributed output grid point field

!     Purpose.
!     --------
! receive a distributed output grid point field from the required 
! processors, as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *orcvgpf *

!        Explicit arguments :
!        --------------------
!        PRCV   : global grid point field to be received
!        PFLD   : if nproc is > 1 then PFLD is the distributed field
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being distributed and buffered
!        KLEVEL : field level (this should be 0 for surface fields)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PFLD does not contain polar values any longer, and non polar
!            values are stored from its element 1.
!    R. El Khatib : 99-12-28 remove poles rows
!        D.Dent   : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,NSTA     ,NONL     ,NPTRFRSTLAT,&
            &NFRSTLAT ,NLSTLAT
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : NLOENG   ,NGPTOTMX ,NGPTOTG
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(OUT)    :: PRCV (NGPTOTG)
REAL_B,INTENT(IN)     :: PFLD (NGPTOTMX)
INTEGER_M,INTENT(IN)  :: KPARAM,KLEVEL

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB,&
             &ILOFF, IOFF, IRCV, ITAG, &
             &J, JA, JB, JGL, JLON


DO JB=1,NPRGPEW
  DO JA=1,NPRGPNS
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
      DO J=NFRSTLAT(1),ILAST
        IOFF = IOFF+NLOENG(J)
      ENDDO
    ENDIF
    IF( NPROC > 1 )THEN
      CALL SET2PE(IRCV,JA,JB,0,0)
      ITAG = MTAGDISTGP
      ILENB = NGPTOTG
      CALL MPL_RECV(PFLD(1:ILENB),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
       & CDSTRING='ORCVGPF:')
    ENDIF
    ILEN = 0
    ILOFF = 0
    DO JGL=IGL1,IGL2
      DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
        PRCV(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=PFLD(ILEN+JLON)
      ENDDO
      ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
      ILOFF = ILOFF + NLOENG(JGL)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE ORCVGPF
