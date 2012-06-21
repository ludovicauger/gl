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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP    , ONLY :         NOUTTYPE 
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY :     NCONF    ,LOBSC1   
USE YOMDIM   , ONLY :    NPROMA   
USE YOMDPHY  , ONLY : NGP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMVAR   , ONLY :      &
 & LTWBGV   ,LTWCGL  
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
USE YOMGRB   , ONLY :             &
 & NGRBBV   ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
 & NGRBCP   ,NGRBSF   ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,&
 & NGRBE    ,NGRBSWL3 ,NGRBSRC  ,NGRBRO   ,NGRBSWL4 ,&
 & NGRBCSF  ,NGRBLSF  ,NGRBFSR  
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMPPC   , ONLY :    M2DGGPL  ,&
 & NO2DGG   ,NO2DGGL  ,&
 & LRSUP  

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
CHARACTER(LEN=1)                 :: CDCONF ! Argument NOT used
INTEGER(KIND=JPIM), EXTERNAL :: ISRCHEQ

CHARACTER (LEN = 1) ::  CLMODE
REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:)
INTEGER(KIND=JPIM) :: IFLDPT(NGP)
INTEGER(KIND=JPIM) :: IFLDGB(NGP)
INTEGER(KIND=JPIM) :: IGRIBIOGG(2,NO2DGG+1)

INTEGER(KIND=JPIM) ::  IEND, IFPT, IGGMAX, IGRIBCD, II, ILPT, INUMFLD, IPCT, IPOS, &
 & IPT, IPTS, IST, J, JCODE, JF, JSTGLO  

LOGICAL :: LLZGP

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZSCALE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttim.h"

#include "prepfdb.intfb.h"
#include "sc2rdg.intfb.h"
#include "wrbudg.intfb.h"
#include "wroutgpgb.intfb.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

!*       1.1   PREPARE FDB

IF (LHOOK) CALL DR_HOOK('WRMLPPLG',0,ZHOOK_HANDLE)
IF(NOUTTYPE == 2) THEN
  CALL PREPFDB
ENDIF
CLMODE='a'

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( .NOT.(LTWBGV.OR.LTWCGL) .AND.&
   & (LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.&
   & NCONF == 131) ) THEN  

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
      ZSCALE = 1.0_JPRB/RG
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
      ZSCALE = 1.0_JPRB/RG
    ELSEIF(IFLDGB(JF) == NGRBSDOR) THEN
      ZSCALE = 1.0_JPRB/RG
    ELSE
      ZSCALE = 1.0_JPRB
    ENDIF
    IF(ZSCALE /= 1.0_JPRB) THEN
      DO J=IFPT,ILPT
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

  CALL WROUTGPGB(ZREAL,NGPTOT,NGPTOTG,NGPTOTMX,IGGMAX,IGRIBIOGG,'s',CLMODE)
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

IF (LHOOK) CALL DR_HOOK('WRMLPPLG',1,ZHOOK_HANDLE)
END SUBROUTINE WRMLPPLG
