MODULE EDIST_SPEC_CONTROL_MOD
CONTAINS
SUBROUTINE EDIST_SPEC_CONTROL(PSPECG,KFDISTG,KFROM,KVSET,PSPEC)

!**** *EDIST_SPEC_CONTROL* - Distribute global spectral array among processors

!     Purpose.
!     --------
!        Routine for distributing spectral array

!**   Interface.
!     ----------
!     CALL EDIST_SPEC_CONTROL(...)

!     Explicit arguments : 
!     -------------------- 
!     PSPECG(:,:) - Global spectral array
!     KFDISTG     - Global number of fields to be distributed
!     KFROM(:)    - Processor resposible for distributing each field
!     KVSET(:)    - "B-Set" for each field
!     PSPEC(:,:)  - Local spectral array
!
!     Externals.  SET2PE - compute "A and B" set from PE
!     ----------  MPL..  - message passing routines

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-04-01

!     ------------------------------------------------------------------


#include "tsmbkind.h"
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

USE TPM_GEN
USE TPM_DIM
USE TPM_DISTR
!rg
USE TPMALD_DISTR
USE TPMALD_DIM
!rg
USE SET2PE_MOD
USE ABORT_TRANS_MOD

IMPLICIT NONE

REAL_B    ,OPTIONAL, INTENT(IN)  :: PSPECG(:,:)
INTEGER_M          , INTENT(IN)  :: KFDISTG
INTEGER_M          , INTENT(IN)  :: KFROM(:)
INTEGER_M          , INTENT(IN)  :: KVSET(:)
REAL_B    ,OPTIONAL, INTENT(OUT) :: PSPEC(:,:)

INTEGER_M :: IDIST(R%NSPEC2_G)
REAL_B    :: ZFLD(R%NSPEC2_G)
INTEGER_M :: JM,JN,II,IFLDR,IFLDS,JFLD,ITAG,JNM,IBSET,ILEN,JA,IERR,ISND
INTEGER_M :: ISENDER,ITAGR,IRCV,ISTA,ISTP,ILENR

!     ------------------------------------------------------------------

! Compute help array for distribution
II = 0
!rgDO JM=0,R%NSMAX
DO JM=0,RALD%NMSMAX
!rg  DO JN=JM,R%NSMAX
  DO JN=0,DALD%NCPL2M(JM)/2-1
!rg    IDIST(II+1) = D%NDIM0G(JM)+(JN-JM)*2
!rg    IDIST(II+2) = D%NDIM0G(JM)+(JN-JM)*2+1
!rg    II = II+2
    IDIST(II+1)= D%NDIM0G(JM)+4*JN
    IDIST(II+2)= D%NDIM0G(JM)+4*JN+1
    IDIST(II+3)= D%NDIM0G(JM)+4*JN+2
    IDIST(II+4)= D%NDIM0G(JM)+4*JN+3
    II=II+4 
  ENDDO
ENDDO

!Distribute spectral array

IFLDR = 0
IFLDS = 0

DO JFLD=1,KFDISTG

  IBSET = KVSET(JFLD)

  ! Send
  IF(KFROM(JFLD) == MYPROC) THEN
    IFLDS = IFLDS+1
    DO JNM=1,R%NSPEC2_G
      ZFLD(IDIST(JNM)) = PSPECG(IFLDS,JNM) 
    ENDDO
    DO JA=1,NPRTRW
      ILEN = D%NPOSSP(JA+1)-D%NPOSSP(JA)
      IF( ILEN > 0 )THEN
        CALL SET2PE(ISND,0,0,JA,IBSET)
        IF( NPROC > 1 )THEN
          ITAG = MTAGDISTSP
          ISTA = D%NPOSSP(JA)
          ISTP = ISTA+ILEN-1
          CALL MPL_SEND(ZFLD(ISTA:ISTP),KDEST=NPRCIDS(ISND),KTAG=ITAG,&
           &CDSTRING='EDIST_SPEC_CONTROL:')
        ENDIF
      ENDIF
    ENDDO
  ENDIF

  !Recieve
  IF( IBSET == MYSETV )THEN

    IF( D%NSPEC2 > 0 )THEN
      IF( NPROC > 1 )THEN
        IRCV = KFROM(JFLD)
        ITAG = MTAGDISTSP
        CALL MPL_RECV(ZFLD(1:D%NSPEC2),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,&
         &KOUNT=ILENR,CDSTRING='EDIST_SPEC_CONTROL:')
        IF( ILENR /= D%NSPEC2 )THEN
          CALL ABORT_TRANS(' EDIST_SPEC_CONTROL: INVALID RECEIVE MESSAGE LENGTH')
        ENDIF
      ENDIF
    ENDIF
    IFLDR = IFLDR+1
    PSPEC(IFLDR,:) = ZFLD(1:D%NSPEC2)
  ENDIF

  !Synchronize processors
  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='EDIST_SPEC_CONTROL:')
  ENDIF

ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE EDIST_SPEC_CONTROL
END MODULE EDIST_SPEC_CONTROL_MOD
