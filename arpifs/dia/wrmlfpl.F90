SUBROUTINE WRMLFPL(CDCONF)

!**** *WRMLFPL*  - writes out the model level and sfc fields in GRIB
!                  lagged mode
!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!       R. El Khatib 98-10-05 calling sequence to extfpf
!       R. El Khatib : 99-03-09 Simplify fullpos control
!       Modified : 99-03-26  J Teixeira    Surface tiling
!       R. El Khatib : 99-12-28 remove poles rows
!       D.Dent       : 00-09-01 convert from MPE to MPL
!       R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : LSPLITOUT,MYPROC   ,NSTROUT  ,NFLDOUT  ,NCOMBFLEN
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,&
            &LFDBOP   ,LOBSC1
USE YOMCT3   , ONLY : NSTEP
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NSPEC2   ,NFPAUXB  ,NFPPHYB  ,NFPDYNB
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNGG    ,LINC     ,NFDBREF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMVAR   , ONLY : LTWBGV   ,LTWCGL
USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC3    ,MSEC4    ,&
            &SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,NTOTENS  ,&
            &NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,NGRBZ    ,&
            &NGRBTCW  ,NGRBTCWV ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
            &NGRBCP   ,NGRBSF   ,NGRBMSL  ,NGRBSDOR ,NGRBTCC  ,&
            &NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,&
            &NGRBSR   ,NGRBE    ,NGRBSWL3 ,NGRBCCC  ,NGRBLCC  ,&
            &NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,NGRBRO   ,NGRBTCO3 ,&
            &NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,NGRBFLSR ,&
            &NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,NGRBBLH  ,&
            &NGRB241  ,NGRB242  ,NGRB249  ,NSTREAM  ,NSYSTEM  ,&
            &NMETHOD
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMAFN   , ONLY : MNAMPDS
USE YOMFPC   , ONLY : CFPFMT   ,MFPPHY   ,NFPPHY
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGPL  ,NFPRGPG
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
USE YOMFP4   , ONLY : NPHYFPB
USE YOMFP4L  , ONLY : NDYNFPL  ,NAUXFPL  ,NGT0FPL  ,NGT03FPL
USE PTRFP4   , ONLY : NFLDFPP
USE YOMFPSC2 , ONLY : NFPROMAL
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISRCHEQ

CHARACTER*1 CDCONF
CHARACTER CLPAR*3,CLEVEL*4
CHARACTER*1 CLMODE,CLP

REAL_B,ALLOCATABLE :: ZREAL(:,:)

INTEGER_M,ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
INTEGER_M,ALLOCATABLE  :: IGRIBIOGG(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, ICHUNKS,  IDAY,  IEF,&
             &IEND, IERR, IF, IFIELDST, IFLD, IFLDOFF, &
             &IFLDOUT, IFLDSCH, IFNLEN, IGGMAX, IGRIBCD, &
             &IHOUR, II, IINC, IJUMP, ILENF, ILENG, &
             &ILVMX, IMAXDYFLD, IMAXFLD, IMIN, IMM, &
             &INF, IPOS, IPT, ISEC, ISKIP, ISPA2L, ISPEC2, &
             &ISPEC2G, ISPECG, IST, ISTAT, ISTROUT, IUGG, &
             &IUNITGG, IWORD, J, &
             &JF, JFLD, JFLOOP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDYN, LLPAR, LLPHY, LLBV

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZFPDAT, ZSCALE


#include "fcttim.h"

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

IF( NFPCT0 <= 0 ) LSPLITOUT=.FALSE.

CLMODE = 'a'


!     *  COMPUTE FIELD POINTERS

LLPHY=CDCONF == 'I'

IMAXFLD=0
IF( CFPFMT == 'GAUSS' ) THEN
  IMAXFLD=NDYNFPL
ENDIF
IF( CFPFMT == 'MODEL' ) THEN
  IMAXFLD=NAUXFPL
ENDIF

ISPA2L=NGT0FPL-NGT03FPL

IF( CFPFMT == 'GAUSS' ) THEN
  IMAXDYFLD = NFPDYNB
ELSE
  IMAXDYFLD = NFPAUXB
ENDIF

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  ALLOCATE(IFLDGB(NFPPHYB))
  ALLOCATE(IFLDPT(NFPPHYB))
  ALLOCATE(IGRIBIOGG(2,NFPPHYB))
ENDIF

!*       1.1   PREPARE FDB

IF(LFDBOP) THEN
  CALL PREPFDB
ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------


IF ( LLPHY.AND..NOT.(LTWBGV.OR.LTWCGL).AND.&
    &(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.NCONF == 131 ) THEN


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT


  IGGMAX=0
  IMAXFLD=NPHYFPB
  LLBV=.FALSE.
! extra case needed for fluxes here , assumed IMAXFLD=NPHYFPB
  DO JFLD=1,IMAXFLD

    IFLD=NFLDFPP(JFLD)

    LLPAR=NPHYFPB > 0.AND.JFLD > 0.AND.JFLD <= NPHYFPB

    IF( LLPAR ) THEN
      IGRIBCD = MNAMPDS(IFLD)
      IPOS  = ISRCHEQ(NFPPHY,MFPPHY,1,IGRIBCD)
      IF( IPOS <= NFPPHY ) THEN
! writing out only if one of the following
        IF((IGRIBCD == NGRBTCC ).OR.(IGRIBCD == NGRB10U ).OR.&
         &(IGRIBCD == NGRB10V ).OR.(IGRIBCD == NGRB2T  ).OR.&
         &(IGRIBCD == NGRB2D  ).OR.(IGRIBCD == NGRBCCC ).OR.&
         &(IGRIBCD == NGRBLCC ).OR.(IGRIBCD == NGRBMCC ).OR.&
         &(IGRIBCD == NGRBHCC ).OR.(IGRIBCD == NGRBBLH ).OR.&
         &(IGRIBCD == NGRBIEWS).OR.(IGRIBCD == NGRBINSS).OR.&
         &(IGRIBCD == NGRBISHF).OR.(IGRIBCD == NGRBIE  ).OR.&
         &(IGRIBCD == NGRBFAL ).OR.&
         &(IGRIBCD == NGRBMSL ).OR.(IGRIBCD == NGRBFSR ).OR.&
         &(IGRIBCD == NGRBFLSR).OR.(IGRIBCD == NGRBTCW ).OR.&
         &(IGRIBCD == NGRBTCWV).OR.(IGRIBCD == NGRBTCO3).OR.&
         &(IGRIBCD == NGRB149).OR.(IGRIBCD == NGRB150).OR.&
         &(IGRIBCD == NGRB153).OR.(IGRIBCD == NGRB154).OR.&
         &(IGRIBCD == 194).OR.(IGRIBCD == NGRB241).OR.&
         &(IGRIBCD == NGRB242).OR.(IGRIBCD == NGRB249))&
         &THEN
          IGGMAX = IGGMAX+1
          IGRIBIOGG(1,IGGMAX) = IGRIBCD
          IGRIBIOGG(2,IGGMAX) = 0
          IFLDPT(IGGMAX) = JFLD
          IFLDGB(IGGMAX) = IGRIBCD
        ENDIF
        IF(IGRIBCD == NGRBBV ) LLBV=.TRUE.
      ELSE
        WRITE(NULOUT,'(A,I3.3)')&
         &' FIELD IN BUFFER BUT PP NOT REQUESTED ...',IGRIBCD           
      ENDIF
    ENDIF

  ENDDO

  IJUMP = MIN(NFPRGPL,NFPROMAL)
  ALLOCATE(ZREAL(NFPRGPL,IGGMAX))

  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)

    II=0
    DO IST=1,NFPRGPL,IJUMP
      IEND  = MIN(IST+IJUMP-1,NFPRGPL)
      ISKIP = IEND-IST+1
      DO J=IST,IEND
        ZREAL(J,JF) = GPFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
      ENDDO
      II = II+NFPPHYB
    ENDDO

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

    ZD1 = RDAW(1)
    ZD2 = RDAW(2)
    ZD3 = RDAW(3)
    ZD4 = RDAW(4)

    IF    (IGRIBCD == NGRBSWL1 ) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD1)
    ELSEIF(IGRIBCD == NGRBSD  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBLSP ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBCP  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBSF  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL2) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD2)
    ELSEIF(IGRIBCD == NGRBSR  ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IGRIBCD == NGRBE   ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL3) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD3)
    ELSEIF(IGRIBCD == NGRBSRC ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBRO  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL4) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD4)
    ELSEIF(IGRIBCD == NGRBCSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBLSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IGRIBCD == NGRBFSR ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IGRIBCD == NGRBSDOR) THEN
      ZSCALE = _ONE_/RG
    ELSE
      ZSCALE = _ONE_
    ENDIF
    IF(ZSCALE /= _ONE_) THEN
      DO J=1,NFPRGPL
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

!  Gather global fields and write out
  IF(IGGMAX > 0) THEN
    CALL WROUTGPGB(ZREAL,NFPRGPL,NFPRGPG,IGGMAX,IGRIBIOGG,'s',CLMODE)
  ENDIF

  DEALLOCATE(ZREAL)

! Write out "budget record"

  IF(LLBV) CALL WRBUDG

ENDIF

!     ---------------------------------------------------------------

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  DEALLOCATE(IFLDGB)
  DEALLOCATE(IFLDPT)
  DEALLOCATE(IGRIBIOGG)
ENDIF

!     ---------------------------------------------------------------

END SUBROUTINE WRMLFPL


