SUBROUTINE COSJR2

!**** *COSJR2*  - COST FUNCTION IN SPECTRAL SPACE, 2D

!     Purpose.
!     --------
!     EVALUATE THE 2D COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJR2D

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!                  Original : 87-10-15 under the name COSTRA
!       Modified F.Bouttier : 95-04-12 transferred to routine COSJR2
!       Modified L.Isaksen  : 95-06-06 Reordering of spectral arrays
!       Modified P.Courtier : 96-02-04 config. 122 and 123
!       Modified L.Isaksen  : 96-04-04 Adapted for Message Passing
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NF3D     ,NFD2D    ,NSMAX    ,NUMP
USE YOMDYN   , ONLY : REFGEO
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
 & SPSP     ,SP5SP
USE YOMSPJB  , ONLY : SP7VOR   ,SP7DIV, SP7SP 
USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
USE YOMVAR   , ONLY : LZOWA
USE YOMCVA   , ONLY : NVA3SP   ,NVA2D
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE MPL_MODULE

IMPLICIT NONE

!      -----------------------------------------------------------
REAL(KIND=JPRB) :: ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
INTEGER(KIND=JPIM) :: ILEV, IM, INM, IREP, IX, JIR, JLEV, JMLOC, JN, JVAR

REAL(KIND=JPRB) :: Z, ZDIV, ZMET, ZRGEO, ZSP, ZVOR, ZZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION FROM COSJR

!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER

!      --------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------

IF (LHOOK) CALL DR_HOOK('COSJR2',0,ZHOOK_HANDLE)
WRITE(NULOUT,'('' COSTRA 2D ====       '')')
ZFSPALT(:,:,:)=FSPALT(:,:,:)
IF (NPSP == 1) ZFSPSUR(:,:)=FSPSUR(:,:)

IREP=0

!*    2. COMPUTATIONS FOR Jref

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMET=1.0_JPRB+REAL(MIN(IM,1),JPRB)
  DO JIR=0,MIN(IM,1)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      IF(LZOWA)THEN
        IX=JMLOC
      ELSE
        IX=JN+1
      ENDIF
      IF(NVA2D >= 1.AND.NPSP == 1)THEN
        ZSP=1.0_JPRB/2.0_JPRB
        Z=ZMET*ZSP*(SP5SP(INM)-SP7SP(INM))**2
        SPSP(INM)=SPSP(INM)+FSURSEL(1)*ZSP*(SP5SP(INM)-SP7SP(INM))*2.0_JPRB
        FSPSUR(1,IX) = FSPSUR(1,IX) + Z
      ENDIF
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        ZRGEO=REFGEO
        ZVOR=-RLAPIN(JN)*ZRGEO/2.0_JPRB
        ZDIV=-RLAPIN(JN)*ZRGEO/2.0_JPRB
        Z=ZMET*ZVOR*(SP5VOR(JLEV,INM)-SP7VOR(JLEV,INM))**2
        IF(NVA3SP >= 1)THEN
          SPVOR(JLEV,INM)=SPVOR(JLEV,INM)+FALTSEL(ILEV,1)*ZVOR &
           & *(SP5VOR(JLEV,INM)-SP7VOR(JLEV,INM))*2.0_JPRB  
          FSPALT (JLEV,1,IX)=FSPALT (JLEV,1,IX)+Z
        ENDIF
        IF(NVA3SP >= 2)THEN
          Z=ZMET*ZDIV*(SP5DIV(JLEV,INM)-SP7DIV(JLEV,INM))**2
          SPDIV(JLEV,INM)=SPDIV(JLEV,INM)+FALTSEL(ILEV,2)*ZDIV &
           & *(SP5DIV(JLEV,INM)-SP7DIV(JLEV,INM))*2.0_JPRB  
          FSPALT (JLEV,2,IX)=FSPALT (JLEV,2,IX)+Z
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO

!*       5. Writes diagnostics.
!           -------------------

ZFSPALT(:,:,:)=FSPALT(:,:,:)-ZFSPALT(:,:,:)
ZZF=0.0_JPRB
DO JMLOC=1,NUMP
  DO JVAR=1,NF3D
    DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)
      ZZF=ZZF+ZFSPALT(JLEV,JVAR,JMLOC)*FALTSEL(ILEV,JVAR)
    ENDDO
  ENDDO
ENDDO
IF (NPSP == 1) THEN
  DO JMLOC=1,NUMP
    DO JVAR=1,NFD2D
      ZZF=ZZF+ZFSPSUR(JVAR,JMLOC)*FSURSEL(JVAR)
    ENDDO
  ENDDO
ENDIF

IF (NPROC > 1) THEN
  CALL MPL_ALLREDUCE(ZZF,'SUM',LDREPROD=.FALSE.,CDSTRING='COSJR2:')
ENDIF

WRITE(UNIT=NULOUT,FMT='(1X,''COSJR2: COST FUNCTION = '',E13.7)')ZZF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COSJR2',1,ZHOOK_HANDLE)
END SUBROUTINE COSJR2
