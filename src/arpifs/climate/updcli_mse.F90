SUBROUTINE UPDCLI_MSE(KGP)

!**** *UPDCLI_MSE*

!     PURPOSE.
!     --------

!     Sends climatolgical data to SURFEX

!**   INTERFACE.
!     ----------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     FAITOU
!     FACILE
!     ARO_PUT_SST

!     AUTHORS.
!     --------


!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,  DR_HOOK
USE YOMDIM   , ONLY : NDGLG,  NDLON 
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOENG  , NGPTOT  ,NGPTOTG 
USE YOMRIP   , ONLY : RSTATI
USE YOMMP    , ONLY : MYPROC, NSTRIN
USE YOMOP    , ONLY :  NAGDIO
USE ELBC0B_MOD, ONLY : TEFRCL
!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM),INTENT(IN)    :: KGP
INTEGER(KIND=JPIM) :: JPCCL
PARAMETER(JPCCL=20)
REAL(KIND=JPRB) ::    ZREALG(NDLON*(NDGLG+2))
REAL(KIND=JPRB) ::    ZFIELDBUF(NGPTOTG)
REAL(KIND=JPRB) ::    ZFIELD(NGPTOT,KGP)
CHARACTER :: CLNOMC*16, CLSTTO*7, CLNOMF*20, CLCST(JPCCL)*20, CLSTTF*6 
INTEGER(KIND=JPIM) :: IREP, INBARI, INDEX, IFIELD, INIMES, INBARP, INULCL1, IZFSST, &
 & IZCT1, IBC1, INUM, IINF, INULCL, JNULCL, IREG
LOGICAL :: LLERFA, LLIMST, LLNOMM, LLOP
REAL(KIND=JPRB) :: ZEPS, ZHOOK_HANDLE 

#include "fcttim.h"
#include "disgrid.intfb.h"
#include "suarpio.intfb.h"
#include "aro_put_sst.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('UPDCLI_MSE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CALL SUARPIO(1)


!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

!*    1.1 Arpege files

CLCST(1)   =  'SURFTEMPERATURE '

LLNOMM=.TRUE.
CLSTTO='OLD'
LLERFA=.TRUE.
LLIMST=.FALSE.
INIMES=1
INBARP=14
CLNOMC='Cadre.Clim'
INULCL1=0
LLOP=.FALSE.
IZFSST=12
IZCT1=1

!*    2. READING MONTHLY VALUES.
!     --------------------------

IF (MYPROC <= NSTRIN) THEN

  !Update SST with LB file instead of clim file.
  IBC1=RSTATI/TEFRCL
  
  !*    2.1 Opening Arpege files
 
  WRITE(UNIT=CLNOMF,FMT='(''ELSCFHARMALBC'',I3.3)') IBC1
  DO JNULCL=1,99
    INQUIRE(UNIT=JNULCL,OPENED=LLOP)
    IF (.NOT.LLOP) EXIT
  ENDDO
  INULCL1=JNULCL

  CALL FAITOU (IREP,INULCL1,LLNOMM,CLNOMF,CLSTTO,&
   & LLERFA,LLIMST,INIMES,INBARP,INBARI,CLNOMC)  
  ZEPS=1.E-10_JPRB
  IINF=0

  IF ( MYPROC == 1 ) WRITE(NULOUT,*)' SUCESSFULLY OPENED ',TRIM(CLNOMF)

ENDIF   ! MYPROC <= NSTRIN

!*    2.4 Indices for horizontal loops

INDEX=NLOENG(1)+1

! Reading and Sending fields

IFIELD=0
INUM=0

!*       2.9 Reading SST

INULCL=INULCL1
IZCT1=IFIELD+IZCT1
IFIELD=IFIELD+1
INUM=INUM+1

IF (MYPROC == NAGDIO(1,INUM)) THEN

  CALL FACILE (IREP,INULCL,CLCST(1)(1:4),1,CLCST(1)(5:), &
   & ZREALG,.FALSE.)  
  
  ZFIELDBUF=ZREALG(INDEX:NGPTOTG+INDEX-1)
  WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',&
   & '' FIELD:'',I3)') CLCST(1),IFIELD  
  CALL DISGRID (INUM,0,NGPTOTG,ZFIELDBUF)
  ZFIELD(:,IFIELD)=ZFIELDBUF(:NGPTOT)
ELSE
! Read distributed data
  CALL DISGRID (INUM,1,NGPTOT,ZFIELD(1,IFIELD))  
ENDIF !MYPROC

CALL FLUSH(NULOUT)

CALL ARO_PUT_SST( NGPTOT, ZFIELD(:,IZCT1) )

!* Close file
IF (MYPROC <= NSTRIN) THEN
  INQUIRE(UNIT=INULCL1,OPENED=LLOP)
    IF (LLOP) CALL FAIRME (IREG,INULCL1,CLSTTF)
ENDIF

IF (LHOOK) CALL DR_HOOK('UPDCLI_MSE',1,ZHOOK_HANDLE)
END SUBROUTINE UPDCLI_MSE
