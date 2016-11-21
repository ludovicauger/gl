SUBROUTINE GRIDFPOS(YDGEOMETRY,YDSURF,LDCFU,LDXFU,LDLAG)

!**** *GRIDFPOS*  - Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        Performs horizontal post-processing on physical fields and
!        fluxes

!**   INTERFACE.
!     ----------
!       *CALL* *GRIDFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDLAG : Post-processing physics fields if called in lagged mode
!           LDCFU : Cumulated fluxes activated
!           LDXFU : Instantaneous fluxes activated

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 05-03-23 Option to subcontract surface field transformation to SURFEX
!      K. Yessad : 28-02-2007 DM-features optimisations in FULL-POS
!      K. Yessad (oct 2010): multi-linear interpolations.
!      K. Yessad (dec 2011): call directly SCAN2M.
!      R. El Khatib : 18-Jul-2012 Move away from SCAN2M.
!      R. El Khatib 31-Aug-2012 new E-zone management
!      P.Marguinaud (sep 2012): disable Further post-processing after FP2SX1
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      P.Marguinaud 01-Oct-2014 More parameters for PREP fields interpolations
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 02-Jul-2015 Cleanings
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LARPEGEF, NFPOS, LECMWF
USE YOMRIP   , ONLY : YRRIP
USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO     ,NFPDOM   ,&
 & NFPSURFEX, LALLOFP,LRAW_BIPER,  NFPBOYD, NFPSFXWRT
USE YOMPFPB  , ONLY : GFPBUF   ,GFPBUF_DEP
USE YOMDFPB  , ONLY : HFPBUF   ,HFPBUF_DEP
USE YOMPHY   , ONLY : YRPHY
USE YOMFPG   , ONLY : NFPRGPL_DEP, LFPOSHOR, NFPDISTRIB, LFPEZO
USE PTRFP4   , ONLY : YRQGFP
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY,INQUIRE_FPRQPHY
USE PTRFPB2  , ONLY : NFPVT0   ,MFPVT0
USE YOMCT3   , ONLY : NSTEP
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPBLOCS_DEP,NFPROMA_DEP
USE YOM4FPOS , ONLY : NCPHYFP  ,NAPHYFP  ,NIPHYFP  ,NFPOSPHY
USE YOMAFN   , ONLY : GFP_PHYDS
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT ,NFPAUXB
USE YOMWFPB  , ONLY : WLAN04   ,WLAN12   ,WLANML&
                   & ,WSEA04   ,WSEA12   ,WSEAML&
                   & ,WSFXPS
USE YOMWFPDS , ONLY : LWLAN12  ,LWLAN04  ,LWSEA12  ,LWSEA04  ,LWSFX04
USE EINT_MOD , ONLY : YRFP

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(INOUT) :: YDSURF
LOGICAL           ,INTENT(IN)    :: LDCFU 
LOGICAL           ,INTENT(IN)    :: LDXFU 
LOGICAL           ,INTENT(IN)    :: LDLAG 
!-----------------------------------------------------------------------------
CHARACTER (LEN = 1) ::  CLCONF
CHARACTER (LEN = 1) ::  CLIOCONF

INTEGER(KIND=JPIM) :: JF, JD, JU, JV, IUCOD, IVCOD

LOGICAL :: LLALLOC=.TRUE.
LOGICAL :: LLRAW, LLBOYD
REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "fp2sx1.h"
#include "fp2sx2.h"
#include "gridfpossfx_init.h"

#include "fpmodcfu.intfb.h"
#include "fpmodxfu.intfb.h"
#include "maxgpfv.intfb.h"
#include "scan2m_hpos.intfb.h"
#include "sufpsuw.intfb.h"
#include "wrhfp.intfb.h"
#include "wrmlfp.intfb.h"
#include "fposhor.intfb.h"
#include "fptrdtoa.intfb.h"
#include "fposhorlag.intfb.h"
#include "fpezo2h.intfb.h"
#include "sufporog.intfb.h"

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRIDFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDSTA=>YDGEOMETRY%YRSTA)
ASSOCIATE(NSTOP=>YRRIP%NSTOP, &
 & SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, YSP_RR=>YDSURF%YSP_RR, &
 & YSP_SB=>YDSURF%YSP_SB)

!-----------------------------------------------------------------------------

LLBOYD=(NFPBOYD==1)
NFPAUXB=0
IF (NFPOSPHY > 0 .OR. NFPVT0 > 0) THEN

  IF(.NOT.LECMWF)THEN
    CALL GRIDFPOSSFX_INIT(YDGEOMETRY)
  ENDIF

!*       2. MODIFY PRECIPITATIONS FIELDS
!           ----------------------------

  IF (LFPOSHOR) THEN
    IF (LDCFU) THEN
      CALL FPMODCFU(YDGEOMETRY)
    ENDIF
    IF (LDXFU) THEN
      CALL FPMODXFU(YDGEOMETRY)
    ENDIF
  ENDIF

!*       3. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       3.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

  WSXI=1.0_JPRB
  WDXI=1.0_JPRB
  IF (YSP_RR%YW%MP0 > 0 .AND. YSP_RR%YW%MP0 < SIZE(SP_RR,DIM=2)) THEN
    CALL MAXGPFV(YDGEOMETRY,SP_RR(:,YSP_RR%YW%MP0,:)  ,WSXI)
  ENDIF
  IF (YSP_SB%YQ%MP0 > 0 .AND. YSP_SB%YQ%MP0 < SIZE(SP_SB,DIM=3)) THEN
    CALL MAXGPFV(YDGEOMETRY,SP_SB(:,1,YSP_SB%YQ%MP0,:),WDXI)
  ENDIF
  WSXO=WSXI
  WDXO=WDXI

!*       4. SETUP SURFACE-DEPENDENT WEIGHTS-RELATED ARRAYS
!           ----------------------------------------------

  IF ((NSTOP == 0) .OR. LLALLOC) THEN

    IF (LWLAN12) THEN
      ALLOCATE(WLAN12(NFPRGPL_DEP,12))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WLAN12   ',SIZE(WLAN12),SHAPE(WLAN12)
      ENDIF
    ENDIF
    IF (LWLAN04) THEN
      ALLOCATE(WLAN04(NFPRGPL_DEP,4))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WLAN04   ',SIZE(WLAN04),SHAPE(WLAN04)
      ENDIF
    ENDIF
    IF (LWLAN12.OR.LWLAN04) THEN
      ALLOCATE(WLANML(NFPRGPL_DEP,5:16))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WLANML   ',SIZE(WLANML),SHAPE(WLANML)
      ENDIF
    ENDIF

    IF (LWSEA12) THEN
      ALLOCATE(WSEA12(NFPRGPL_DEP,12))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WSEA12   ',SIZE(WSEA12),SHAPE(WSEA12)
      ENDIF
    ENDIF
    IF (LWSEA04) THEN
      ALLOCATE(WSEA04(NFPRGPL_DEP,4))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WSEA04   ',SIZE(WSEA04),SHAPE(WSEA04)
      ENDIF
    ENDIF
    IF (LWSEA12.OR.LWSEA04) THEN
      ALLOCATE(WSEAML(NFPRGPL_DEP,5:16))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WSEAML   ',SIZE(WSEAML),SHAPE(WSEAML)
      ENDIF
    ENDIF

    IF (LWSFX04) THEN
      ALLOCATE(WSFXPS(NFPRGPL_DEP,4,16))
      IF (LALLOFP) THEN
        WRITE(NULOUT,9990) 'WSFXPS   ',SIZE(WSFXPS),SHAPE(WSFXPS)
      ENDIF
    ENDIF

    LLALLOC=.FALSE.
    IF (LWLAN12.OR.LWLAN04.OR.LWSEA12.OR.LWSEA04.OR.LWSFX04) THEN
      CALL SUFPSUW(YDGEOMETRY,YDSURF)
    ENDIF
  ENDIF

!*       5. PERFORM POST-PROCESSING ON AUXILARY FIELDS
!           ------------------------------------------

  IF (NFPVT0 > 0) THEN

!*       5.1 Setup request

    NFPBFIN =NFPVT0
    NFPBFOUT=NFPVT0

    CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,NFPVT0)
    IF (NPRINTLEV >= 1.OR. LALLOFP) THEN
      CALL INQUIRE_FPRQPHY(YRQGFP,'YRQGFP',NULOUT)
    ENDIF
    DO JF=1,NFPVT0
      YRQGFP%ICOD(JF)=MFPVT0(JF)
      YRQGFP%ILEV(JF)=1
      YRQGFP%IDOM(1,JF)=NFPDOM
      YRQGFP%IVEC(JF)=0
    ENDDO
    DO JF=1,NFPVT0
      DO JD=1,NFPDOM
        YRQGFP%IDMP(JD,1,JF)=JD
      ENDDO
    ENDDO
    DO JV=1,NFPVT0
      IVCOD=YRQGFP%ICOD(JV)
      IF (GFP_PHYDS(IVCOD)%IORDR < 0) THEN
        ! V => find U :
        DO JU=1,NFPVT0
          IUCOD=YRQGFP%ICOD(JU)
          IF (GFP_PHYDS(IUCOD)%IORDR > 0) THEN
            IF (GFP_PHYDS(IUCOD)%CLPAIR == GFP_PHYDS(IVCOD)%CLPAIR) THEN
              YRQGFP%IVEC(JU)=1
              YRQGFP%IVEC(JV)=-JU 
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDDO 

    CLCONF='G'

 !*      5.2 Interpolations

    ALLOCATE(ZFPBUF1(YRFP%NASLB1,NFPBFIN))

    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2M_HPOS  '',A1)') NSTEP,CLCONF
!   Temporary quick&dirty fix :
    ALLOCATE(HFPBUF(NFPROMA,NFPAUXB,NFPBLOCS))
!   Ouf !
    CALL SCAN2M_HPOS(YDGEOMETRY,YDSURF,CLCONF,ZFPBUF1)
    NULLIFY(HFPBUF)

    ALLOCATE(GFPBUF_DEP(NFPROMA_DEP,NFPVT0,NFPBLOCS_DEP))
    IF (LALLOFP) THEN
      WRITE(NULOUT,9990) 'GFPBUF_DEP',SIZE(GFPBUF_DEP),SHAPE(GFPBUF_DEP)
    ENDIF
    NULLIFY(GFPBUF)
    CALL FPOSHOR(ZFPBUF1,CLCONF,GFPBUF_DEP)
    DEALLOCATE(ZFPBUF1)

    IF ((NFPDISTRIB > 0).AND.LFPEZO.AND.LRAW_BIPER) THEN
      LLRAW=.TRUE.
      ALLOCATE(GFPBUF(NFPROMA,NFPVT0,NFPBLOCS))
      CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,GFPBUF,GFPBUF_DEP)
      DEALLOCATE(GFPBUF_DEP)
      CALL FPOSHORLAG(YDSTA,PFP=GFPBUF,CDCONF=CLCONF)
    ELSE
      IF (NFPDISTRIB > 0) THEN
        ALLOCATE(GFPBUF(NFPROMA,NFPVT0,NFPBLOCS))
        CALL FPTRDTOA(NFPVT0,GFPBUF_DEP,GFPBUF)
        DEALLOCATE(GFPBUF_DEP)
      ELSE
!       nfproma=nfproma_dep
        GFPBUF => GFPBUF_DEP(:,:,:)
      ENDIF
      IF (.NOT.LFPEZO) THEN
        CALL FPOSHORLAG(YDSTA,PFP=GFPBUF,CDCONF=CLCONF)
      ELSE
        IF (LRAW_BIPER) THEN
          LLRAW=.TRUE.
          CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,GFPBUF)
          CALL FPOSHORLAG(YDSTA,PFP=GFPBUF,CDCONF=CLCONF)
        ELSE
          LLRAW=.FALSE.
          CALL FPOSHORLAG(YDSTA,PFP=GFPBUF,CDCONF=CLCONF)
          CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,GFPBUF)
        ENDIF
      ENDIF
    ENDIF

!*       5.4 Spectral fit of interpolated orography

    IF (NFPOS == 2) THEN
      CALL SUFPOROG
    ENDIF

    IF (NFPSURFEX == 1) THEN
      ! Subcontract some surface fields
      CALL FP2SX1(YDGEOMETRY,YDSURF)
      NFPOSPHY = 0_JPIM
    ENDIF

  ELSE

!   Provisional dummy allocation
    ALLOCATE(GFPBUF(NFPROMA,NFPVT0,NFPBLOCS))

  ENDIF


!*       6. PERFORM POST-PROCESSING ON MAIN FIELDS
!           --------------------------------------

  IF (NFPOSPHY > 0) THEN

!*       6.1 Setup request

    NFPBFIN =NFPOSPHY
    NFPBFOUT=NFPOSPHY

    CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,NFPOSPHY)
    IF (NPRINTLEV >= 1.OR. LALLOFP) THEN
      CALL INQUIRE_FPRQPHY(YRQGFP,'YRQGFP',NULOUT)
    ENDIF
    DO JF=1,NFPOSPHY
      YRQGFP%ICOD(JF)=NCPHYFP(JF)
      YRQGFP%ILEV(JF)=1
      YRQGFP%IDOM(1,JF)=NAPHYFP(JF)
      YRQGFP%IVEC(JF)=0
    ENDDO
    DO JF=1,NFPOSPHY
      DO JD=1,NAPHYFP(JF)
        YRQGFP%IDMP(JD,1,JF)=NIPHYFP(JD,JF)
      ENDDO
    ENDDO
    DO JV=1,NFPOSPHY
      IVCOD=YRQGFP%ICOD(JV)
      IF (GFP_PHYDS(IVCOD)%IORDR < 0) THEN
        ! V => find U :
        DO JU=1,NFPOSPHY
          IUCOD=YRQGFP%ICOD(JU)
          IF (GFP_PHYDS(IUCOD)%IORDR > 0) THEN
            IF (GFP_PHYDS(IUCOD)%CLPAIR == GFP_PHYDS(IVCOD)%CLPAIR) THEN
              YRQGFP%IVEC(JU)=1
              YRQGFP%IVEC(JV)=-JU
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDDO

    CLCONF='P'

!*       6.2 Interpolations

    ALLOCATE(ZFPBUF1(YRFP%NASLB1,NFPBFIN))

    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2M_HPOS  '',A1)') NSTEP,CLCONF
!   Temporary quick&dirty fix :
    ALLOCATE(HFPBUF(NFPROMA,NFPAUXB,NFPBLOCS))
!   Ouf !
    CALL SCAN2M_HPOS(YDGEOMETRY,YDSURF,CLCONF,ZFPBUF1)

    ALLOCATE(HFPBUF_DEP(NFPROMA_DEP,NFPOSPHY,NFPBLOCS_DEP))
    NULLIFY(HFPBUF)
    CALL FPOSHOR(ZFPBUF1,CLCONF,HFPBUF_DEP)
    DEALLOCATE(ZFPBUF1)

    IF ((NFPDISTRIB > 0).AND.LFPEZO.AND.LRAW_BIPER) THEN
      LLRAW=.TRUE.
      ALLOCATE(HFPBUF(NFPROMA,NFPOSPHY,NFPBLOCS))
      CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,HFPBUF,HFPBUF_DEP)
      DEALLOCATE(HFPBUF_DEP)
      CALL FPOSHORLAG(YDSTA,HFPBUF,CLCONF,PAUX=GFPBUF)
    ELSE
      IF (NFPDISTRIB > 0) THEN
        ALLOCATE(HFPBUF(NFPROMA,NFPOSPHY,NFPBLOCS))
        CALL FPTRDTOA(NFPOSPHY,HFPBUF_DEP,HFPBUF)
        DEALLOCATE(HFPBUF_DEP)
      ELSE
!       nfproma=nfproma_dep
        HFPBUF => HFPBUF_DEP(:,:,:)
      ENDIF
      IF (.NOT.LFPEZO) THEN
        CALL FPOSHORLAG(YDSTA,HFPBUF,CLCONF,PAUX=GFPBUF)
      ELSE
        IF (LRAW_BIPER) THEN
          LLRAW=.TRUE.
          CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,HFPBUF)
          CALL FPOSHORLAG(YDSTA,HFPBUF,CLCONF,PAUX=GFPBUF)
        ELSE
          LLRAW=.FALSE.
          CALL FPOSHORLAG(YDSTA,HFPBUF,CLCONF,PAUX=GFPBUF)
          CALL FPEZO2H(YDSTA,LLBOYD,LLRAW,CLCONF,HFPBUF)
        ENDIF
      ENDIF
    ENDIF

  ENDIF

!*       7. RELEASE SURFACE-DEPENDENT WEIGHTS-RELATED ARRAYS
!           ------------------------------------------------

  IF (NSTOP == 0) THEN
    IF (LWLAN12) THEN
      DEALLOCATE(WLAN12)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WLAN12   '
      ENDIF
    ENDIF
    IF (LWLAN04) THEN
      DEALLOCATE(WLAN04)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WLAN04   '
      ENDIF
    ENDIF
    IF (ALLOCATED(WLANML)) THEN
      DEALLOCATE(WLANML)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WLANML   '
      ENDIF
    ENDIF
    IF (LWSEA12) THEN
      DEALLOCATE(WSEA12)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WSEA12   '
      ENDIF
    ENDIF
    IF (LWSEA04) THEN
      DEALLOCATE(WSEA04)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WSEA04   '
      ENDIF
    ENDIF
    IF (ALLOCATED(WSEAML)) THEN
      DEALLOCATE(WSEAML)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WSEAML   '
      ENDIF
    ENDIF
    IF (LWSFX04) THEN
      DEALLOCATE(WSFXPS)
      IF (LALLOFP) THEN
        WRITE(NULOUT,9991) 'WSFXPS   '
      ENDIF
    ENDIF
  ENDIF

  IF ((NFPSURFEX == 2) .AND. (NFPSFXWRT == 0)) THEN
    CLIOCONF='I'
    CALL FP2SX2(YDGEOMETRY,YDSURF,CLIOCONF)
    NFPOSPHY = 0_JPIM
  ENDIF

!*       8. OUTPUT
!           ------

  IF (NFPOSPHY > 0) THEN

!*       8.1 Write out

    CLIOCONF='I'
    IF (LARPEGEF) THEN
      CALL WRHFP(YDGEOMETRY,YDSURF,CLIOCONF)
    ELSE
      CALL WRMLFP(YDGEOMETRY,YDSURF,CLIOCONF,LDLAG)
    ENDIF

    ! GFPBUF will be deallocated at the end of dynfpos 
    ! because it may be used in the dynamic part
    IF (NFPDISTRIB > 0) THEN
      DEALLOCATE(HFPBUF)
    ELSE
      DEALLOCATE(HFPBUF_DEP)
      NULLIFY(HFPBUF)
    ENDIF
  ENDIF

ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

! ---------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GRIDFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE GRIDFPOS

