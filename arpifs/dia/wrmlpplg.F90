SUBROUTINE WRMLPPLG(CDCONF)

!**** *WRMLPPLG*  - writes out some model level fields in GRIB

!     Purpose.
!     --------
!     Write out model level fields in lagged mode, after going
!     into grid-point space and calling the physics.

!**   Interface.
!     ----------
!        *CALL* *WRMLPPLG(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!         GRIBEX   - GRIB coding
!         WRBUDG   - write out "budget record"
!         MODNSEC  - modify GRIB headers


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MARS users guide

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-25 (From WRMLPPL)
!       Modified : 94-04-26 M.Hamrud (introduction of MODNSEC)
!       Modified : 94-06-13 C.Temperton (spectral RT option)
!       Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!       Modified : 95-10-20 M.Hamrud (Interface block for EXTGPF)
!       Modified : 95-10-20 M.Hamrud (Merge with DM version)
!       Modified : 96-10-09 F. Rabier (add timestep in PP of increments)
!       Modified : 97-10-14 G. Mozdzynski (support mpi-io)
!    R. El Khatib : 99-12-28 remove poles rows
!       Modified : 00-09-01 D.Dent: convert from MPE to MPL
!       Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                         parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTROUT  ,&
            &NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,NPTRLL   ,&
            &NBSETLEV ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,&
            &NPRTRW   ,LSPRT    ,LOBSC1   ,&
            &NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,&
            &NSMAX    ,NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D    ,&
            &NDGSA
USE YOMDPHY  , ONLY : NGP
USE YOMSP    , ONLY : SPAUX
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,&
            &CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,&
            &LINC     ,NFDBREF  ,NLPATH
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,&
            &LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,&
            &LTWCGL
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,&
            &NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,&
            &NGRBT    ,NGRBW    ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
            &NGRBCP   ,NGRBSF   ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,&
            &NGRBE    ,NGRBSWL3 ,NGRBSRC  ,NGRBRO   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFSR
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMPPC   , ONLY : M3DSPM   ,M2DGGPL  ,MGGLEV   ,&
            &NO2DGG   ,NO3DSPM  ,NO2DGGL  ,NOGGLEV ,&
            &LRSUP


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISRCHEQ


CHARACTER*1 CDCONF
CHARACTER*1 CLMODE
REAL_B, ALLOCATABLE :: ZFPDAT(:,:)
REAL_B, ALLOCATABLE :: ZREAL(:,:)
REAL_B :: ZBUF (NGPTOTG)
REAL_B, ALLOCATABLE :: ZGP(:,:)
INTEGER_M :: IGRIB(NSPEC2G),IGRIG(NGPTOTG)
INTEGER_M :: IFLDPT(NGP)
INTEGER_M :: IFLDGB(NGP),IFLDLV(NGP)
INTEGER_M :: IGRIBIOGG(2,NO2DGG+1)
INTEGER_M :: IGRIBIOEX(2,NGP)
INTEGER_M :: IGRIBIOSH(4,NS3D*NFLEVG+NS2D)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IBSET, ID1, IDAY, IDD, IEF, IEND,&
             &IERR, IEXMAX, IF, IFLDOUT, IFPT, IGGMAX, &
             &IGRIBCD, IHOUR, IHOUR1, IHOURS, II, IINC, &
             &IJUMP, ILEN, ILENF, ILENG, ILEV, ILEVEL, &
             &ILEVLC, ILOCLV, ILPT, IM1, IMIN, IMM, IMTS, &
             &INF, INUMFLD, IPCT, IPOS, IPROCA, &
             &IPT, IPTS, IRCV, ISEC, ISHMAX, ISND, &
             &ISP, IST, ISTAT, ITAG, IWORD, IYYMMD, &
             &IYYYY, IYYYY1, J, JA, JCODE, JF, JFLOOP, &
             &JGL, JLEV, JM, JN, JSTGLO, IMUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLZGP

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZSCALE

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------


!*       1.1   PREPARE FDB

IF(NOUTTYPE == 2) THEN
  CALL PREPFDB
ENDIF
CLMODE='a'


!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------


!*       2.1 Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset

ISHMAX = 0
IF(NO3DSPM > 0) THEN

!     VERTICAL VORTICITY.

  IGRIBCD = NGRBW
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF

!     TEMPERATURE

  IGRIBCD = NGRBT
  IF(LSPRT.AND.ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF

  ILEVLC = NUMLL(MYSETV)
  ALLOCATE(ZFPDAT(NSPEC2,ISHMAX))

  DO JF=1,ISHMAX

    IGRIBCD = IGRIBIOSH(1,JF)
    ILEVEL = IGRIBIOSH(2,JF)
    IBSET  = IGRIBIOSH(3,JF)
    ILOCLV = IGRIBIOSH(4,JF)

    IF( IBSET == MYSETV )THEN
      IF    ( IGRIBCD == NGRBW )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPAUX(ILOCLV,J,1)
        ENDDO
      ELSEIF( IGRIBCD == NGRBT )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPAUX(ILOCLV,J,2)
        ENDDO
      ELSE
        CALL ABOR1(' WRMLPPLG: SH INVALID IGRIBCD ')
      ENDIF
    ENDIF

  ENDDO

  CALL WROUTSPGB(ZFPDAT,ISHMAX,IGRIBIOSH,'m') 

  DEALLOCATE(ZFPDAT)

ENDIF


!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( .NOT.(LTWBGV.OR.LTWCGL) .AND.&
     &(LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.&
      &NCONF == 131) ) THEN

  LLZGP = GPPBUF%IPACK /= 1
  IF (LLZGP) THEN
    ALLOCATE(ZGP(NPROMA,NGP))
  ENDIF



!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1
  IPTS = NGPTOT
  ILPT = NGPTOT

  INUMFLD = NMAXGCOD
  IPT     = 0
  IGGMAX=0
  DO JCODE=1,NO2DGGL
    IGRIBCD = M2DGGPL(JCODE)
    IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,IGRIBCD)
    IF(IPOS <= INUMFLD) THEN
      IPT = IPT+1
      IFLDPT(IPT) = NFLDPTP(IPOS)
      IFLDGB(IPT) = IGRIBCD
      IGGMAX = IGGMAX+1
      IGRIBIOGG(1,IGGMAX) = IGRIBCD
    ELSE
      IF(IGRIBCD /= NGRBBV) THEN
        WRITE(NULOUT,'(A,I4,A)') ' WRMLPPLG - GRIB CODE ',IGRIBCD,' NOT FOUND '
      ENDIF
    ENDIF
  ENDDO

  IGRIBIOGG(2,:) = 0

  ALLOCATE(ZREAL(NGPTOT,IGGMAX))

  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)
    II=0
    IPCT=1
    DO JSTGLO=1,NGPTOT,NPROMA
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      IF( GPPBUF%IPACK == 1 )THEN
        DO J=JSTGLO,JSTGLO+IEND-IST
          ZREAL(J,JF)=GPPBUF%GPBUF(II*NPROMA+(IFLDPT(JF)-1)*IEND+J-JSTGLO+1)
        ENDDO
        II=II+GPPBUF%IFIELDS
      ELSE
        CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)
        DO J=JSTGLO,JSTGLO+IEND-IST
          ZREAL(J,JF)=ZGP(J-JSTGLO+1,IFLDPT(JF))
        ENDDO
      ENDIF
    ENDDO


!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

    ZD1 = 0.07_JPRB
    ZD2 = 0.21_JPRB
    ZD3 = 0.72_JPRB
    ZD4 = 1.89_JPRB
    IF    (IFLDGB(JF) == NGRBSWL1 ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBSD  ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBLSP ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBCP  ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBSF  ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBSWL2) THEN
      ZSCALE = 1.0E-3_JPRB*ZD1/ZD2
    ELSEIF(IFLDGB(JF) == NGRBSR  ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(JF) == NGRBE   ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBSWL3) THEN
      ZSCALE = 1.0E-3_JPRB*ZD1/ZD3
    ELSEIF(IFLDGB(JF) == NGRBSRC ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBRO  ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBSWL4) THEN
      ZSCALE = 1.0E-3_JPRB*ZD1/ZD4
    ELSEIF(IFLDGB(JF) == NGRBCSF ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBLSF ) THEN
      ZSCALE = 1.0E-3_JPRB
    ELSEIF(IFLDGB(JF) == NGRBFSR ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(JF) == NGRBSDOR) THEN
      ZSCALE = _ONE_/RG
    ELSE
      ZSCALE = _ONE_
    ENDIF
    IF(ZSCALE /= _ONE_) THEN
      DO J=IFPT,ILPT
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

  CALL WROUTGPGB(ZREAL,NGPTOT,NGPTOTG,IGGMAX,IGRIBIOGG,'s',CLMODE)
  DEALLOCATE(ZREAL)
!*       4.4   WRITE OUT BUDGET RECORD
  IF(ISRCHEQ(NO2DGGL,M2DGGPL,1,128) <= NO2DGGL) THEN
    CALL WRBUDG
  ENDIF

  IF (LLZGP) THEN
    IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)
  ENDIF

ENDIF



!      -----------------------------------------------------------

RETURN
END SUBROUTINE WRMLPPLG
