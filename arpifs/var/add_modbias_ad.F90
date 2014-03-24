SUBROUTINE ADD_MODBIAS_AD(KLEN,KBLK,KGLO,PB1,YDGPERR,YDSL)

!     Author.
!     ------
!        Y.Tremolet

!     Modifications.
!     -------------
!        Original   : 28-Jul-2005
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!    -------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMODERR, ONLY : NTYPE_MODERR, MERROBS
USE EINT_MOD , ONLY : SL_STRUCT
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KLEN,KBLK,KGLO
REAL(KIND=JPRB), INTENT(IN)    :: PB1(:,:)
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGPERR
TYPE(SL_STRUCT), INTENT(IN)    :: YDSL

INTEGER(KIND=JPIM) :: ibgn,jl,il,ioff,jj,ii,jf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)
IF (LHOOK) CALL DR_HOOK('ADD_MODBIAS_AD',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=3) CALL ABOR1('ADD_MODBIAS_AD: Error model error type')

ibgn=kglo-1

DO jf=1,YDGPERR%NG3D
  ioff=MERROBS(jf)-1
  DO jl=1,NFLEVG
    il=ioff+jl
    DO jj=1,klen
      ii=YDSL%NSLCORE(ibgn+jj)
      YDGPERR%GP3D(jj,jl,jf,kblk)=YDGPERR%GP3D(jj,jl,jf,kblk)+PB1(ii,il)
    ENDDO
  ENDDO
ENDDO

DO jf=1,YDGPERR%NG2D
  ioff=MERROBS(YDGPERR%NG3D+jf)
  DO jj=1,klen
    ii=YDSL%NSLCORE(ibgn+jj)
    YDGPERR%GP2D(jj,jf,kblk)=YDGPERR%GP2D(jj,jf,kblk)+PB1(ii,ioff)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ADD_MODBIAS_AD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ADD_MODBIAS_AD
