SUBROUTINE RDFPINC

!**** *RDFPINC*  - reads in the TL trajectory of the model
!                  from ARPEGE/GRIB files.

!     Purpose.
!     --------
!        Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *RDFPINC

!        Explicit arguments :     none
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See RDTRA documentation

!     Externals.
!     ----------
!        SUINIF   - READ DATA FROM GRIB/ARPEGE FILES
!        CPGRIDF  - COPY GRID-POINT WORK FILES/BUFFERS
!        CHGRIDF  - ADD/SUB GRID-POINT WORK FILES/BUFFERS
!        WRSPBUF  - WRITE SPECTRAL WORK FILES/BUFFERS
!        RDSPBUF  - WRITE SPECTRAL WORK FILES/BUFFERS
!        CMAC     - NORMAL MODE INITIALIZATION
!        SPECRTSM   - CONVERT TV to T, or T to TV (Shared Memory).
!        SPECRTDM   - CONVERT TV to T, or T to TV (Distributed Memory).
!        SUGPQLIMSM - Limit Q to between 0. and QSat
!        SUGPQLIMDM - Limit Q to between 0. and QSat (Dist Memory)
!        SUSPQLIMSM - Limit Q to between 0. and QSat (.NOT.LGPQ)
!        SUSPQLIMDM - Limit Q to between 0. and QSat (.NOT.LGPQ) (Dist Memory)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original    : 96-02-23
!     Erik Andersson : 96-04-25  Code for grid-point q and LSPRT
!     Lars Isaksen   : 96-05-05  Adapted for Message Passing
!     Erik Andersson : 96-07-08  Fujitsu vectorisation
!     Adrian Simmons : 96-11-25  No humidity increment if dry background
!     J.-N. Thepaut  : 97-03-12  No humidity increment above 300 hPa
!     F. Taillefer   : 98-03-28  Message Passing for MF
!     F.Bouttier/M.Hortal 98-01-23 Shrink LADJORO constructs to ease maintenance
!     E.Holm         : 98-06-28  Included grid-point ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM/DM'.
!     V.Casse        : 99-02     modification suspqlim
!     Adrian Simmons : 99-10-25  Reinstate humidity inc for dry background
!     JN Thepaut     : 00-06     disable suspqlim if canari called after 4dvar
!      D.Salmond     : 15-10-01  FULLIMP mods
!     Y.Tremolet     : 02-05-21  Form increment before adding to BG.
!     -------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : LSPRT    ,LALLOPR ,LCANARI, LFULLIMP
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFGPUA   ,&
            &NFLSUR   ,NSPEC2   ,NS3D     ,NS2D     ,LGPQ     ,&
            &LGPO3    , LCLDPIN
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPQ      ,SPSP, &
            &SPVOR    ,SPDIV
USE YOMPHY   , ONLY : LREASUR
USE YOMGPUAB , ONLY : GPUABUF
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMGEM   , ONLY : NSTAGP   ,VBH      ,VAH      ,NGPTOT
USE YOMMP    , ONLY : NPSP
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATED_GRIDPOINT_BUFFER, &
                             & ALLOCATE_GRIDPOINT_BUFFER,  &
                             & DEALLOCATE_GRIDPOINT_BUFFER, &
                             & gridpoint_buffer
USE YOMCMA   , ONLY : NRESUPD  
USE YOMVAR   , ONLY : NUPTRA
USE YOMFIMP  , ONLY : SPVORX, SPTX, SPSPX, SPDIVX

!   ---------------------------------------------------------------------------
IMPLICIT NONE

! * LOCAL REAL ARRAYS:
REAL_B :: ZPA3(NFLSUR,NSPEC2,NS3D)
REAL_B :: ZPA2(NSPEC2,NS2D)
REAL_B :: ZINC3(NFLSUR,NSPEC2,NS3D)
REAL_B :: ZINC2(NSPEC2,NS2D)
REAL_B :: ZFTDAT(NSPEC2)
REAL_B, ALLOCATABLE :: ZSQOLD(:,:), ZZSQOLD(:)
REAL_B, ALLOCATABLE :: ZSTREF(:), ZSQREF(:), ZFQDAT(:)
REAL_B, ALLOCATABLE :: ZDTREF(:), ZDQREF(:)
REAL_B, ALLOCATABLE :: ZSPGP0(:), ZTMIN(:)
TYPE(gridpoint_buffer) :: GINCBUF

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IFLDS, ILEVI, JFLD, JJLEV, JLEV, KFIRST, KLAST
INTEGER_M :: JLOCLV, J

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLCLDPIN, LLCOR, LLIMDRYQ,  LLREASUR, LLSPRT

! * LOCAL REAL SCALARS:
REAL_B :: ZPREF, ZPTEST

INTERFACE
#include "gpnorm2.h"
END INTERFACE

!     ------------------------------------------------------------------

LLCOR=.NOT.LGPQ .AND..NOT.LECMWF.AND..NOT.(LCANARI.AND.NRESUPD>1)

!     ------------------------------------------------------------------
!*    1.    OLD SPECTRAL ARRAY (BG-HR)
!           --------------------------

WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES BG'
CALL SPNORM(0)

!*    1.4   IF LGPQ/LGPO3, SAVE GRID-POINT Q/O3 (BG-HR)
!*          ELSE,    SAVE SPECTRAL Q

IF(LGPQ.OR.LGPO3) THEN
  IF (.NOT.ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER ('GAUXBUF',GAUXBUF,GPUABUF%IFIELDS,&
           & GPUABUF%IPACK)
  ENDIF
  CALL CPGRIDF(GPUABUF,GAUXBUF)
ELSEIF(LLCOR) THEN

!*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

  ILEVI=0
  ZPTEST=30000._JPRB
  ZPREF=100000._JPRB

  DO JLEV=0,NFLEVG
    IF((VAH(JLEV)+VBH(JLEV)*ZPREF) <= ZPTEST) THEN
      ILEVI=ILEVI+1
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'RDFPINC: ILEVI = ', ILEVI

!*    SAVE BG-HR OF HUMIDITY

  ALLOCATE(ZSQOLD(ILEVI+1,NSPEC2))
  DO JLEV=1,ILEVI+1
    ZSQOLD(JLEV,:)=SPQ(JLEV,:)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*    2.    nmi(BG-HR), followed by Tv-to-T of BG-HR
!           ----------------------------------------

!*    2.1   INITIALISE AND SAVE nmi(BG-HR)

WRITE(NULOUT,*) ' RDFPINC: NORMS OF (HIGH-RES BG)'
CALL SPNORM(0)


!*    2.3   Convert BG-HR to T if necessary.

IF(LSPRT) THEN
  CALL SPECRTDM(1)
ENDIF
LLSPRT=LSPRT
LSPRT=.FALSE.

!     ------------------------------------------------------------------
!*    3.    READ AN AND BG-LR AND CONSTITUTE (BG-HR + deltaX)
!           -------------------------------------------------

IF (NUPTRA>0) THEN

!*    3.0   Copy BG-HR
ZPA3(:,:,:)=SPA3(:,:,:)
IF (NPSP == 1) ZPA2(:,:)  =SPA2(:,:)

!*    3.0   We're only going to read upper-air fields, AN & BG-LR.
!           Not cloud fields.

LLREASUR=LREASUR
LREASUR=.FALSE.
LLCLDPIN=LCLDPIN
LCLDPIN=.FALSE.

!*    3.2   ANALYSIS

!*    3.2.1 READ ARPEGE OR GRIB DATA (AN), T not RT.

CALL SUINIF(7)
WRITE(NULOUT,*) ' RDFPINC: NORMS OF LOW-RES AN'
CALL SPNORM(0)

!*    3.2.2 Save LR AN

ZINC3(:,:,:)=SPA3(:,:,:)
IF (NPSP == 1) ZINC2(:,:)  =SPA2(:,:)

!*    3.2.3 GP-Q/O3, COMPUTE AUX(BG-HR - BG-LR) + UA(AN). Result in UA.

IF(LGPQ) THEN
  KFIRST = 1
  KLAST  = NFLEVG
  IF (LGPO3) KLAST = KLAST + NFLEVG
  CALL ALLOCATE_GRIDPOINT_BUFFER('GINCBUF',GINCBUF,GPUABUF%IFIELDS,&
           & GPUABUF%IPACK)
  CALL CPGRIDF(GPUABUF,GINCBUF)
ENDIF

!*    3.1   BACKGROUND

!*    3.1.1 READ ARPEGE OR GRIB DATA (BG-LR), T not RT.

CALL SUINIF(6)
WRITE(NULOUT,*) ' RDFPINC: NORMS OF LOW-RES BG'
CALL SPNORM(0)

!*    3.1.2 Subtract BG-LR from AN-LR to get INC-LR

ZINC3(:,:,:)=ZINC3(:,:,:)-SPA3(:,:,:)
IF (NPSP == 1) ZINC2(:,:)  =ZINC2(:,:)  -SPA2(:,:)

!*    3.1.3 GP-Q/O3, COMPUTE AUX(BG-HR) - UA(BG-LR). Result in AUX.
!           LOGICAL IS SET TO FORCE INCREMENT TO ZERO IF BG-HR IS DRY

IF(LGPQ) THEN
  LLIMDRYQ=.FALSE.
  KFIRST = 1
  KLAST  = NFLEVG
  IF (LGPO3) KLAST = KLAST + NFLEVG
  CALL CHGRIDF('SUB',LLIMDRYQ,1,NFGPUA,KFIRST,KLAST,GINCBUF,GPUABUF)
ENDIF

!*    3.1   BACKGROUND

!*    3.1.2 Add INC-LR to BG-HR

SPA3(:,:,:)=ZPA3(:,:,:) + ZINC3(:,:,:)
IF (NPSP == 1) SPA2(:,:)  =ZPA2(:,:) + ZINC2(:,:)

IF(LGPQ) THEN
  LLIMDRYQ=.FALSE.
  KFIRST = 1
  KLAST  = NFLEVG
  IF (LGPO3) KLAST = KLAST + NFLEVG
  CALL CPGRIDF(GAUXBUF,GPUABUF)
  CALL CHGRIDF('ADD',LLIMDRYQ,1,NFGPUA,KFIRST,KLAST,GPUABUF,GINCBUF)

  CALL DEALLOCATE_GRIDPOINT_BUFFER(GAUXBUF)
  CALL DEALLOCATE_GRIDPOINT_BUFFER(GINCBUF)
ENDIF

!*    3.9   End of AN and BG-LR read. Re-set temporary switches.

LREASUR=LLREASUR
LCLDPIN=LLCLDPIN

ENDIF   ! NUPTRA

!     ------------------------------------------------------------------
!*    4.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

!*    4.1   Modify grid-point q so that RH is between 0 and 1.

IF(LGPQ) THEN
  CALL SUGPQLIMDM
ELSE

!*    4.2   OVERWRITE ZSQREF BY THE HUMIDITY INCREMENT AT LEVEL I.
!*          ZSQREF CONTAINS NOW THE CORRECTION TERM
!*          ZSTREF CONTAINS THE REFERENCE LEVEL TEMPERATURE

  IF (LLCOR) THEN
    ALLOCATE(ZSTREF(NSPEC2))
    ALLOCATE(ZSQREF(NSPEC2))

    ALLOCATE(ZSPGP0(NGPTOT))
    ALLOCATE(ZDTREF(NGPTOT))
    ALLOCATE(ZDQREF(NGPTOT))

    ZSTREF(:)=SPT(ILEVI+1,:)
    ZSQREF(:)=SPQ(ILEVI+1,:)-ZSQOLD(ILEVI+1,:)

    CALL SPEREE(1,1,SPSP,ZSPGP0)
    CALL SPEREE(1,1,ZSTREF,ZDTREF)
    CALL SPEREE(1,1,ZSQREF,ZDQREF)

    DEALLOCATE(ZSQREF)
    DEALLOCATE(ZSTREF)
    ALLOCATE(ZFQDAT(NSPEC2))
    ALLOCATE(ZZSQOLD(NSPEC2))
    ALLOCATE(ZTMIN(NGPTOT))

!* ATTENTION la boucle doit etre dans ce sens !!!
    DO JLEV=NFLEVG,1,-1
      ZFTDAT(:)=SPT(JLEV,:)
      ZFQDAT(:)=SPQ(JLEV,:)
      JJLEV = MIN(JLEV, ILEVI+1)
      ZZSQOLD(:)=ZSQOLD(JJLEV,:)

!*    4.3   Modify spectral q so that RH is between 0 and 1 (+ smoothing above 375).

      CALL SUSPQLIMDM(ZFTDAT,ZFQDAT,ZSPGP0,ZDQREF,&
       &ZDTREF,ZZSQOLD,JLEV,ILEVI,ZTMIN)
      SPQ(JLEV,:)=ZFQDAT(:)
    ENDDO

    DEALLOCATE(ZFQDAT)
    DEALLOCATE(ZSPGP0)
    DEALLOCATE(ZDQREF)
    DEALLOCATE(ZDTREF)
    DEALLOCATE(ZZSQOLD)
  ENDIF
ENDIF

!*    4.4   Convert to RT from T, if necessary.

LSPRT = LLSPRT
IF(LSPRT) THEN
  CALL SPECRTDM(0)
ENDIF


IF(LFULLIMP)THEN
  DO JLOCLV=1,NFLSUR
    DO J=1,NSPEC2
      SPTX(JLOCLV,J)=SPT(JLOCLV,J)
    ENDDO

    DO J=1,NSPEC2
      SPVORX(JLOCLV,J)=SPVOR(JLOCLV,J)
    ENDDO


    DO J=1,NSPEC2
      SPDIVX(JLOCLV,J)=SPDIV(JLOCLV,J)
    ENDDO
  ENDDO
  
  DO J=1,NSPEC2
    SPSPX(J)=SPSP(J)
  ENDDO

ENDIF

!     ------------------------------------------------------------------
!*    7.    Finished
!           --------

WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES AN'
CALL SPNORM(0)
IF (LGPQ.OR.LGPO3) THEN
  DO JFLD=1,NFGPUA,NFLEVG
    IFLDS=MIN(NFLEVG,NFGPUA-JFLD+1)
    CALL GPNORM2 (IFLDS,JFLD,GPUABUF)
  ENDDO
ENDIF


!     ------------------------------------------------------------------
RETURN
END SUBROUTINE RDFPINC
