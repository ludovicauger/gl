SUBROUTINE WRGPA(KUNIT)

!**** *WRGPA*  - Write the spectral fields to FA as grid-point 
!                   fields (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.
!              as grid-point fields

!**   Interface.
!     ----------
!        *CALL* *WRGPA(.....)*

!        Explicit arguments :
!        --------------------
!        SPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 22-06-10 from wrspeca  M. Hortal AEMET
!      D. Degrauwe  : Feb 2012 Adaptation for cy38
!      R. El Khatib : 23-Mar-2012 NIOLEVG management
!      P. Marguinaud: 11-Sep-2012 Use IOFLDDESC_MOD, MTAG_WRGPA tag, move pre/post
!                                 transformations from WRMLPPA inside WRGPA
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NF3D
USE YOMLAP   , ONLY : YRLAP
USE YOMCT0   , ONLY : LNHDYN, LELAM, NCONF, LSPRT 
USE YOMDYN   , ONLY : SIDELP
USE YOMMP0   , ONLY : MYSETV, NPRTRV
USE YOMMP    , ONLY : YRMP
USE YOMFA    , ONLY : YFAPSI, YFAKHI, YFAT, YFAPD, YFAVD, YFASP, YFAUGEO, YFAVGEO, &
 & YFAFSP1, YFAFSP2, YFAFSP3, YFAFSP4, YFAFSP5
USE YOMVAR   , ONLY : LTWGRA
USE YOMDYNA  , ONLY : LNHX, LRWSDLR
USE YOMSENS  , ONLY : LGRVOL
USE YOMGEM   , ONLY : YRGEM
USE YOMVERT  , ONLY : YRVAB
USE YOM_YGFL , ONLY : YGFL, YGFLC   
USE YOMSP    , ONLY : SPDIV, SPGFL, SPOR, SPSP, &
 & SPSPD, SPSVD, SPVOR, SPT, SPUB, SPVB, SPNHX
USE YOMSP5   , ONLY : SP5SP
USE YOMAFN   , ONLY : GFP_GFIS
USE YOMMCUF  , ONLY : NCUFNR, RMCUFFP
USE YOMTAG   , ONLY : MTAG_MFIO_WRGPA

USE IOFLDDESC_MOD, ONLY : IOFLDDESC
!      -----------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! logical unit for file

!      -----------------------------------------------------------

!     IFLDSPG: total number of fields to read
!     CLPREF : prefix of fields to read 
!     CLSUFF : suffix of fields to read
!     ILEVG  : global level of fields to read
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field written to file
!     ZSPBUF : spectral buffer fields to write ; 

INTEGER(KIND=JPIM) :: IFLDSPG, IFLDSPL, IPT,  JGFL, JSP
INTEGER(KIND=JPIM) :: JFLD, IFLDG
INTEGER(KIND=JPIM) :: I3DINI
LOGICAL   :: LLINOR
REAL(KIND=JPRB)    ::    ZWGHT(YRDIMV%NFLEVL)

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
REAL(KIND=JPRB),  ALLOCATABLE :: ZSPBUF(:,:), ZSPU(:,:), ZSPV(:,:)
REAL(KIND=JPRB),  ALLOCATABLE :: ZGPBUF(:,:)
REAL(KIND=JPRB),  ALLOCATABLE :: ZSPBUFTSP(:),ZGDSP(:),ZGD5SP(:)

REAL(KIND=JPRB),  ALLOCATABLE :: ZSPT(:,:)
REAL(KIND=JPRB),  ALLOCATABLE :: ZSPSPD(:,:),ZSPSVD(:,:),ZSPSP(:)
REAL(KIND=JPRB),  ALLOCATABLE :: ZSPNHX(:,:)

INTEGER(KIND=JPIM) :: IFLDSCH(NPRTRV), IVSETOFF(NPRTRV), JSETV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "especrt.intfb.h"
#include "specrt.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "abor1.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "evduvgeo.intfb.h"
#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "wrgp2fa.intfb.h"


!      -----------------------------------------------------------
ASSOCIATE(NFLSUR=>YRDIMV%NFLSUR, NFLEVL=>YRDIMV%NFLEVL, NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NPTRLL=>YRMP%NPTRLL, MYLEVS=>YRMP%MYLEVS, NBSETLEV=>YRMP%NBSETLEV, &
 & NBSETSP=>YRMP%NBSETSP)
IF (LHOOK) CALL DR_HOOK('WRGPA',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------


!        2.1    COMPUTE T FROM RT AND Q

! * "Tv" is saved in ZSPT;
!   one then computes "T" from "Tv" and "q" and fills SPT with "T".
IF (LSPRT) THEN
  ALLOCATE(ZSPT(NFLSUR,NSPEC2))
  ZSPT(1:NFLSUR,1:NSPEC2)=SPT(1:NFLSUR,1:NSPEC2)
  IF (LELAM) THEN
    CALL ESPECRT(1)
  ELSE
    CALL SPECRT(1)
  ENDIF
ENDIF

!       2.2     COMPUTE PD,VD

IF (LNHDYN) THEN
  IF (LRWSDLR) ALLOCATE(ZSPSP(NSPEC2))
  ALLOCATE(ZSPSPD(NFLSUR,NSPEC2))
  ALLOCATE(ZSPSVD(NFLSUR,NSPEC2))
  IF (LNHX) ALLOCATE(ZSPNHX(NFLSUR,NSPEC2))
 
!   copy to avoid overwriting
  IF (LRWSDLR) ZSPSP(:)=SPSP(:)
  ZSPSPD(:,:)=SPSPD(:,:)
  ZSPSVD(:,:)=SPSVD(:,:)
  IF (LNHX) ZSPNHX(:,:)=SPNHX(:,:)

!   scaling
  CALL SPNH_CONV_NHVAR(.TRUE.)
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(.TRUE.)
ENDIF

!       2.3     WRITE OUT SPECTRAL DATA

I3DINI=0
LLINOR = .TRUE.

!        0.1 Compute geographical wind from Vorticity, Divergence & mean wind

IF (LELAM) THEN
  ALLOCATE(ZSPU(NFLSUR,NSPEC2))
  ALLOCATE(ZSPV(NFLSUR,NSPEC2))
  WRITE (NULOUT,*)' WRGPA : VOR,DIV + MEAN U,V --> U.GEO,V.GEO '
  CALL EVDUVGEO(SPVOR,SPDIV,SPUB,SPVB,ZSPU,ZSPV)
ENDIF

!*       1. FIND NUMBER OF FIELDS TO WRITE TO FILE
!           --------------------------------------

!        1.2 Count fields

IFLDSPG=0
! Orography :
IF (LLINOR) THEN
  IFLDSPG=IFLDSPG+1
ENDIF
! Ps and 3D fields :
IF (I3DINI == 0) THEN
  IFLDSPG = IFLDSPG + 1 + NF3D*NFLEVG + NCUFNR
ENDIF
! Take out the "X" part of divergence when set
IF (LNHX) THEN
  IFLDSPG = IFLDSPG - NFLEVG
ENDIF
! Remove Spectral GFL not Required in output
DO JGFL=1, YGFL%NUMFLDS
  IF (YGFLC(JGFL)%LSP) THEN
    IF (.NOT. YGFLC(JGFL)%LREQOUT) THEN
      IFLDSPG=IFLDSPG-NFLEVG
    ENDIF   
  ENDIF
ENDDO

!*       2. WRITE TO FILE
!           -------------

!        2.1 Setup various local variables related to file

IF (IFLDSPG > 0) THEN

  ALLOCATE (YLFLDSC (IFLDSPG))
  IPT=0

  ! Orography :
  IF (LLINOR) THEN
    IPT=IPT+1
    YLFLDSC(IPT)%CPREF=GFP_GFIS%CLNAME(1:4)
    YLFLDSC(IPT)%ILEVG=0
    YLFLDSC(IPT)%ILEVL=0
    YLFLDSC(IPT)%IVSET=NBSETSP
    YLFLDSC(IPT)%CSUFF=GFP_GFIS%CLNAME(5:)
  ENDIF

  ! Ps and 3D fields :
  IF (I3DINI == 0) THEN
    IPT=IPT+1
    YLFLDSC(IPT)%CPREF=YFASP%CLNAME(1:4)
    YLFLDSC(IPT)%ILEVG=0
    YLFLDSC(IPT)%ILEVL=0
    YLFLDSC(IPT)%IVSET=NBSETSP
    YLFLDSC(IPT)%CSUFF=YFASP%CLNAME(5:)
    IF (NCUFNR>=1) THEN
      IPT=IPT+1
      YLFLDSC(IPT)%CPREF=YFAFSP1%CLNAME(1:4)
      YLFLDSC(IPT)%ILEVG=0
      YLFLDSC(IPT)%ILEVL=0
      YLFLDSC(IPT)%IVSET=NBSETSP
      YLFLDSC(IPT)%CSUFF=YFAFSP1%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=2) THEN
      IPT=IPT+1
      YLFLDSC(IPT)%CPREF=YFAFSP2%CLNAME(1:4)
      YLFLDSC(IPT)%ILEVG=0
      YLFLDSC(IPT)%ILEVL=0
      YLFLDSC(IPT)%IVSET=NBSETSP
      YLFLDSC(IPT)%CSUFF=YFAFSP2%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=3) THEN
      IPT=IPT+1
      YLFLDSC(IPT)%CPREF=YFAFSP3%CLNAME(1:4)
      YLFLDSC(IPT)%ILEVG=0
      YLFLDSC(IPT)%ILEVL=0
      YLFLDSC(IPT)%IVSET=NBSETSP
      YLFLDSC(IPT)%CSUFF=YFAFSP3%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=4) THEN
      IPT=IPT+1
      YLFLDSC(IPT)%CPREF=YFAFSP4%CLNAME(1:4)
      YLFLDSC(IPT)%ILEVG=0
      YLFLDSC(IPT)%ILEVL=0
      YLFLDSC(IPT)%IVSET=NBSETSP
      YLFLDSC(IPT)%CSUFF=YFAFSP4%CLNAME(5:)
    ENDIF
    IF (NCUFNR>=5) THEN
      IPT=IPT+1
      YLFLDSC(IPT)%CPREF=YFAFSP5%CLNAME(1:4)
      YLFLDSC(IPT)%ILEVG=0
      YLFLDSC(IPT)%ILEVL=0
      YLFLDSC(IPT)%IVSET=NBSETSP
      YLFLDSC(IPT)%CSUFF=YFAFSP5%CLNAME(5:)
    ENDIF
    IF (NF3D > 0) THEN
      YLFLDSC(IPT+1:)%CPREF='S   '
      DO JFLD=IPT+1, IFLDSPG
        YLFLDSC(JFLD)%ILEVG = MOD(JFLD-(IPT+1),NFLEVG) + 1
        YLFLDSC(JFLD)%IVSET = NBSETLEV(YLFLDSC(JFLD)%ILEVG)
        YLFLDSC(JFLD)%ILEVL = YLFLDSC(JFLD)%ILEVG-NPTRLL(YLFLDSC(JFLD)%IVSET)+1
      ENDDO 
      ! Psi & Khi or U & V :
      IF (LELAM) THEN
        YLFLDSC(IPT+1:IPT+NFLEVG)%CSUFF=YFAUGEO%CLNAME(1:12)
        YLFLDSC(IPT+NFLEVG+1:IPT+2*NFLEVG)%CSUFF=YFAVGEO%CLNAME(1:12)
      ELSE
        YLFLDSC(IPT+1:IPT+NFLEVG)%CSUFF=YFAPSI%CLNAME(1:12)
        YLFLDSC(IPT+NFLEVG+1:IPT+2*NFLEVG)%CSUFF=YFAKHI%CLNAME(1:12)
      ENDIF
      IPT=IPT+2*NFLEVG
      ! Temperature :
      YLFLDSC(IPT+1:IPT+NFLEVG)%CSUFF=YFAT%CLNAME(1:12)
      IPT=IPT+NFLEVG
      ! Pressure departure & Vertical divergence:
      IF (LNHDYN) THEN
        YLFLDSC(IPT+1:IPT+NFLEVG)%CSUFF=YFAPD%CLNAME(1:12)
        YLFLDSC(IPT+NFLEVG+1:IPT+2*NFLEVG)%CSUFF=YFAVD%CLNAME(1:12)
        IPT=IPT+2*NFLEVG
      ENDIF
      ! Other prognostic variables :
      DO JGFL=1, YGFL%NUMFLDS
        IF (YGFLC(JGFL)%LSP) THEN
          IF (YGFLC(JGFL)%LREQOUT) THEN
             YLFLDSC(IPT+1:IPT+NFLEVG)%CSUFF=YGFLC(JGFL)%CNAME(1:12)
             IPT=IPT+NFLEVG
          ENDIF   
        ENDIF
      ENDDO
    ENDIF
  ENDIF

  IF (IPT /= IFLDSPG) THEN
    CALL ABOR1('WRGPA : FIELDS DESCRIPTORS ARE UNCOMPLETE !')
  ENDIF 

  DO JSETV = 1, NPRTRV
    IFLDSCH (JSETV)  = COUNT (YLFLDSC%IVSET == JSETV)
  ENDDO

  IVSETOFF (1) = 0 
  DO JSETV = 2, NPRTRV
    IVSETOFF (JSETV) = IFLDSCH (JSETV-1) + IVSETOFF (JSETV-1)
  ENDDO

  IFLDSPL = IFLDSCH (MYSETV)

  ALLOCATE (ZSPBUF (IFLDSPL, NSPEC2))
  ALLOCATE (ZGPBUF (NGPTOT, IFLDSPG))

  DO JFLD = 1, IFLDSPL
    IFLDG = IVSETOFF (MYSETV) + JFLD
    IF (YLFLDSC(IFLDG)%CSUFF == GFP_GFIS%CLNAME(5:)) THEN
      ! Orography :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPOR(JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFASP%CLNAME(5:)) THEN
      ! Surface pressure :
      IF (LTWGRA) THEN
        ! Write gradient w.r.t. surface pressure dJ/dps=dJ/(ps.dLogps)
        WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
        ALLOCATE(ZSPBUFTSP(NSPEC2),ZGDSP(NGPTOT),ZGD5SP(NGPTOT))
        ZSPBUFTSP(1:NSPEC2)=SPSP(1:NSPEC2)
        IF (LELAM) THEN
          CALL ESPEREE(1,1,ZSPBUFTSP,ZGDSP)
        ELSE
          CALL SPEREE(1,1,ZSPBUFTSP,ZGDSP)
        ENDIF
        IF (NCONF/100 /= 1) THEN
          ZSPBUFTSP(1:NSPEC2)=SP5SP(1:NSPEC2)
          IF (LELAM) THEN
            CALL ESPEREE(1,1,ZSPBUFTSP,ZGD5SP)
          ELSE
            CALL SPEREE(1,1,ZSPBUFTSP,ZGD5SP)
          ENDIF
        ELSE
          ! In variational, SP5SP is corrupted by COSJC and COSJG
          ! Use approximate Ps=1015hPa
          ZGD5SP(1:NGPTOT)=LOG(YRVAB%VP00)
        ENDIF
        ZGDSP(1:NGPTOT)=ZGDSP(1:NGPTOT)/EXP(ZGD5SP(1:NGPTOT))
        IF (LELAM) THEN
          CALL EREESPE(1,1,ZSPBUFTSP,ZGDSP)
        ELSE
          CALL REESPE(1,1,ZSPBUFTSP,ZGDSP)
        ENDIF
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=ZSPBUFTSP(JSP)
        ENDDO
        DEALLOCATE(ZSPBUFTSP,ZGDSP,ZGD5SP)
      ELSE
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=SPSP(JSP)
        ENDDO
      ENDIF
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSP(JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAFSP1%CLNAME(5:) .AND. NCUFNR >=1) THEN
      ! Filtered ln Ps nr 1 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,1)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAFSP2%CLNAME(5:) .AND. NCUFNR >=2) THEN
      ! Filtered ln Ps nr 2 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,2)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAFSP3%CLNAME(5:) .AND. NCUFNR >=3) THEN
      ! Filtered ln Ps nr 3 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,3)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAFSP4%CLNAME(5:) .AND. NCUFNR >=4) THEN
      ! Filtered ln Ps nr 4 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,4)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAFSP5%CLNAME(5:) .AND. NCUFNR >=5) THEN
      ! Filtered ln Ps nr 5 for monitoring the coupling updates 
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=RMCUFFP(JSP,0,5)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAUGEO%CLNAME(1:12)) THEN
      ! Wind/x momentum
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=ZSPU(YLFLDSC(IFLDG)%ILEVL,JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAVGEO%CLNAME(1:12)) THEN
      ! Wind/y momentum :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=ZSPV(YLFLDSC(IFLDG)%ILEVL,JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAPSI%CLNAME(1:12)) THEN
      ! Psi : 
      IF (LTWGRA) THEN
        IF (LGRVOL) THEN
          ZWGHT(1:NFLEVL)=1.0_JPRB/SIDELP(MYLEVS(1:NFLEVL))
        ELSE
          ZWGHT(1:NFLEVL)=1.0_JPRB
        ENDIF
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=&
              & SPDIV(YLFLDSC(IFLDG)%ILEVL,JSP)*YRLAP%RLAPDI(YRLAP%NVALUE(JSP))*&
              & ZWGHT(YLFLDSC(IFLDG)%ILEVL)  
        ENDDO
      ELSE
        DO JSP=1,NSPEC2
          ZSPBUF(JFLD,JSP)=&
                & SPDIV(YLFLDSC(IFLDG)%ILEVL,JSP)*YRLAP%RLAPIN(YRLAP%NVALUE(JSP))  
        ENDDO
      ENDIF
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAKHI%CLNAME(1:12)) THEN
      ! Khi :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=&
            & SPVOR(YLFLDSC(IFLDG)%ILEVL,JSP)*YRLAP%RLAPIN(YRLAP%NVALUE(JSP))  
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAT%CLNAME(1:12)) THEN
      ! Temperature :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPT(YLFLDSC(IFLDG)%ILEVL,JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAPD%CLNAME(1:12)) THEN
      ! NH Pressure departure :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSPD(YLFLDSC(IFLDG)%ILEVL,JSP)
      ENDDO
    ELSEIF (YLFLDSC(IFLDG)%CSUFF == YFAVD%CLNAME(1:12)) THEN
      ! NH vertical divergence :
      DO JSP=1,NSPEC2
        ZSPBUF(JFLD,JSP)=SPSVD(YLFLDSC(IFLDG)%ILEVL,JSP)
      ENDDO
    ELSE
      ! Other prognostic variables :
      DO JGFL=1, YGFL%NUMFLDS
        IF (YGFLC(JGFL)%LSP) THEN
          IF (YLFLDSC(IFLDG)%CSUFF == YGFLC(JGFL)%CNAME(1:12)) THEN
            DO JSP=1,NSPEC2
              ZSPBUF(JFLD,JSP) = &
                    & SPGFL(YLFLDSC(IFLDG)%ILEVL,JSP,YGFLC(JGFL)%MPSP)  
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO 

  IF (LELAM) THEN
      CALL ESPEREE(IFLDSPG,IFLDSPG,ZSPBUF,ZGPBUF)
  ELSE
    CALL SPEREE(IFLDSPG,IFLDSPG,ZSPBUF,ZGPBUF)
  ENDIF

  DEALLOCATE(ZSPBUF)

  CALL WRGP2FA (IFLDSPG, ZGPBUF, YLFLDSC, KUNIT, KTAG=MTAG_MFIO_WRGPA)

  DEALLOCATE (YLFLDSC)

  IF(ALLOCATED(ZGPBUF)) DEALLOCATE(ZGPBUF)

ENDIF ! (IFLDSPG > 0)

!        2.2 Release conditionnally allocated arrays

IF (LELAM) THEN
  DEALLOCATE(ZSPU)
  DEALLOCATE(ZSPV)
ENDIF


!       1.4    RESTORE Tv IN SPECTRAL ARRAYS

IF (LSPRT) THEN
  SPT(1:NFLSUR,1:NSPEC2)=ZSPT(1:NFLSUR,1:NSPEC2)
  DEALLOCATE(ZSPT)
ENDIF

!       2.4    RESTORE NH MODEL VARIABLES IN SPECTRAL ARRAYS

IF (LNHDYN) THEN
  IF (LRWSDLR) SPSP(:)=ZSPSP(:)
  SPSPD(:,:)=ZSPSPD(:,:)
  SPSVD(:,:)=ZSPSVD(:,:)
  IF (LNHX) SPNHX(:,:)=ZSPNHX(:,:)
  
  IF (LRWSDLR) DEALLOCATE(ZSPSP) 
  DEALLOCATE(ZSPSPD)
  DEALLOCATE(ZSPSVD)
  IF (LNHX) DEALLOCATE(ZSPNHX)
ENDIF

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGPA',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE WRGPA
