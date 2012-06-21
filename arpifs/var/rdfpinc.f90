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
!     J.-N. Thepaut  : 97-03-12  No humidity increment above 375 hPa
!     F. Taillefer   : 98-03-28  Message Passing for MF
!     F.Bouttier/M.Hortal 98-01-23 Shrink LADJORO constructs to ease maintenance
!     E.Holm         : 98-06-28  Included grid-point ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM/DM'.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : LCRAYPVP ,LIOGPUA  ,LIOGAUX  ,LSPRT    ,
     &            LADJORO  ,LMESSP   ,LALLOPR
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NFGPUA   ,
     &            NFLSUR   ,NSPEC2   ,NS3D     ,NS2D     ,LGPQ     ,
     &            LGPO3    , LCLDPIN
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPQ      ,SPSP
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMPHY   , ONLY : LREASUR
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGAUX
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMAUXB  , ONLY : GAUXBUF  ,NLENAUXB
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL(L)
      REAL ZPA3(NFLSUR,NSPEC2,NS3D)
      REAL ZPA2(NSPEC2,NS2D)
      REAL ZFTDAT(NSPEC2)
      REAL, ALLOCATABLE :: ZZPA3(:,:,:,:), ZZPA2(:,:,:)
      REAL, ALLOCATABLE :: ZSQOLD(:,:), ZZSQOLD(:)
      REAL, ALLOCATABLE :: ZSQREF(:), ZSTREF(:), ZFQDAT(:)
      REAL, ALLOCATABLE :: ZSPGP0(:)

      INTERFACE
#include "gpnorm2.h"
      END INTERFACE

!     ------------------------------------------------------------------
!*    0.    ALLOCATE TEMPORARY MEMORY FOR SPECTRAL ARRAYS (not CRAY)
!           --------------------------------------------------------

      LLINMEM=LMESSP .OR. .NOT.LCRAYPVP
      LLCOR=.NOT.LGPQ .AND..NOT.LECMWF
      IF (.NOT.LECMWF) LLSPRT=.FALSE.
      IF (LLINMEM) THEN
        ALLOCATE(ZZPA3(NFLSUR,NSPEC2,NS3D,2))
        ALLOCATE(ZZPA2(NSPEC2,NS2D,2))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZZPA3    ',SIZE(ZZPA3),SHAPE(ZZPA3)
          WRITE(NULOUT,9990) 'ZZPA2    ',SIZE(ZZPA2),SHAPE(ZZPA2)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*    1.    OLD SPECTRAL ARRAY (BG-HR)
!           --------------------------

      WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES BG'
      CALL SPNORM(0)

!*    1.1   SAVE SPECTRAL FIELDS (BG-HR)

      IF (LLINMEM) THEN
        ZZPA3(:,:,:,1)=SPA3(:,:,:)
        IF (NPSP.EQ.1) ZZPA2(:,:,1)=SPA2(:,:)
      ELSE
        CALL WRSPBUF(SPA3,SPA2,1)
      ENDIF

!*    1.4   IF LGPQ/LGPO3, SAVE GRID-POINT Q/O3 (BG-HR)
!*          ELSE,    SAVE SPECTRAL Q

      IF(LGPQ.OR.LGPO3) THEN
        IF (NLENAUXB.GT.0.AND..NOT.ALLOCATED(GAUXBUF)) THEN
          ALLOCATE(GAUXBUF(NLENAUXB))
          IF (LALLOPR) WRITE(NULOUT,9990) 'GAUXBUF  ',
     &     SIZE(GAUXBUF),SHAPE(GAUXBUF)
          IF(NLENAUXB.NE.NLENGUB) THEN
            WRITE(NULERR,*)'NLENAUXB.NE.NLENGUB ',NLENAUXB,NLENGUB
            CALL ABOR1('RDFPINC')
          ENDIF
        ENDIF 
        CALL CPGRIDF(NIOGAUX,NIOGPUA,NFGPUA,GPUABUF,GAUXBUF,
     &               NLENGUB,NSTAGUB,LIOGPUA,LIOGAUX,NPCKFGU,NEXPBGU)
      ELSEIF(LLCOR) THEN
        ILEVI=0
        ZPTEST=30000.
        ZPREF=100000.

        ALLOCATE(ZSQREF(NSPEC2))
        ALLOCATE(ZSTREF(NSPEC2))
        ALLOCATE(ZZSQOLD(NSPEC2))
        ALLOCATE(ZSQOLD(NFLSUR,NSPEC2))

!*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

        DO JLEV=0,NFLEVG
          IF((VAH(JLEV)+VBH(JLEV)*ZPREF).LE.ZPTEST) THEN
            ILEVI=ILEVI+1
          ENDIF
        ENDDO

!*    SAVE BG-HR OF HUMIDITY AS WELL AS THE REFERENCE

        ZSQREF(:)=SPQ(ILEVI+1,:)
        ZSQOLD(:,:)=SPQ(:,:)
      ENDIF

!     ------------------------------------------------------------------
!*    2.    nmi(BG-HR), followed by Tv-to-T of BG-HR
!           ----------------------------------------

!*    2.1   INITIALISE AND SAVE nmi(BG-HR)

      IF(LADJORO) THEN
        ITNMI=NITNMI
        NITNMI=2
        CALL CMAC
        NITNMI=ITNMI
        WRITE(NULOUT,*) ' RDFPINC: NORMS OF NMI(HIGH-RES BG)'
      ELSE  
        WRITE(NULOUT,*) ' RDFPINC: NORMS OF (HIGH-RES BG)'
      ENDIF  
      CALL SPNORM(0)

      IF (LLINMEM) THEN
        ZZPA3(:,:,:,2)=SPA3(:,:,:)
        IF (NPSP.EQ.1) ZZPA2(:,:,2)=SPA2(:,:)
      ELSE
        CALL WRSPBUF(SPA3,SPA2,2)
      ENDIF

!*    2.2   Read BG-HR

      IF (LLINMEM) THEN
        SPA3(:,:,:)=ZZPA3(:,:,:,1)
        IF (NPSP.EQ.1) SPA2(:,:)=ZZPA2(:,:,1)
      ELSE
        CALL RDSPBUF(SPA3,SPA2,1)
      ENDIF

!*    2.3   Convert BG-HR to T if necessary.

      IF(LSPRT) THEN
        IF( LMESSP )THEN
          CALL SPECRTDM(1)
        ELSE
          CALL SPECRTSM(1)
        ENDIF
      ENDIF
      LLSPRT=LSPRT
      LSPRT=.FALSE.

!*    2.4   Copy BG-HR

      ZPA3(:,:,:)=SPA3(:,:,:)
      IF (NPSP.EQ.1) ZPA2(:,:)  =SPA2(:,:)

!     ------------------------------------------------------------------
!*    3.    READ AN AND BG-LR AND CONSTITUTE (BG-HR + deltaX)
!           -------------------------------------------------

!*    3.0   We're only going to read upper-air fields, AN & BG-LR.
!           Not cloud fields.

      LLREASUR=LREASUR
      LREASUR=.FALSE.
      LLCLDPIN=LCLDPIN
      LCLDPIN=.FALSE.

!*    3.1   BACKGROUND FIRST

!*    3.1.1 READ ARPEGE OR GRIB DATA (BG-LR), T not RT.

      CALL SUINIF(6)
      WRITE(NULOUT,*) ' RDFPINC: NORMS OF LOW-RES BG'
      CALL SPNORM(0)

!*    3.1.2 Subtract BG-LR from BG-HR 

      ZPA3(:,:,:)=ZPA3(:,:,:)-SPA3(:,:,:)
      IF (NPSP.EQ.1) ZPA2(:,:)  =ZPA2(:,:)  -SPA2(:,:)

!*    3.1.3 GP-Q/O3, COMPUTE AUX(BG-HR) - UA(BG-LR). Result in AUX.
!           LOGICAL IS SET TO FORCE INCREMENT TO ZERO IF BG-HR IS DRY

      IF(LGPQ) THEN
        LLIMDRYQ=.TRUE.
        KFIRST = 1
        KLAST  = NFLEVG
        IF (LGPO3) KLAST = KLAST + NFLEVG
        CALL CHGRIDF('SUB',LLIMDRYQ,NIOGAUX,NIOGPUA,1
     &              ,NFGPUA,KFIRST,KLAST,GAUXBUF,GPUABUF
     &              ,NLENGUB,NSTAGUB,LIOGAUX,LIOGPUA,NPCKFGU,NEXPBGU)
      ENDIF

!*    3.2   ANALYSIS

!*    3.2.1 READ ARPEGE OR GRIB DATA (AN), T not RT.

      CALL SUINIF(7)
      WRITE(NULOUT,*) ' RDFPINC: NORMS OF LOW-RES AN'
      CALL SPNORM(0)

!*    3.2.2 Add AN to (BG-HR - BG-LR)

      SPA3(:,:,:)=SPA3(:,:,:)+ZPA3(:,:,:)
      IF (NPSP.EQ.1) SPA2(:,:)  =SPA2(:,:)  +ZPA2(:,:)

!*    3.2.3 GP-Q/O3, COMPUTE AUX(BG-HR - BG-LR) + UA(AN). Result in UA.

      IF(LGPQ) THEN
        KFIRST = 1
        KLAST  = NFLEVG
        IF (LGPO3) KLAST = KLAST + NFLEVG
        CALL CHGRIDF('ADD',LLIMDRYQ,NIOGAUX,NIOGPUA,2
     &              ,NFGPUA,KFIRST,KLAST,GAUXBUF,GPUABUF
     &              ,NLENGUB,NSTAGUB,LIOGAUX,LIOGPUA,NPCKFGU,NEXPBGU)
        DEALLOCATE(GAUXBUF)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'GAUXBUF  '
        ENDIF
      ENDIF

!*    3.9   End of AN and BG-LR read. Re-set temporary switches.

      LREASUR=LLREASUR
      LCLDPIN=LLCLDPIN

!     ------------------------------------------------------------------
!*    4.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

!*    4.1   Modify grid-point q so that RH is between 0 and 1.

      IF(LGPQ) THEN
        IF (LMESSP) THEN
          CALL SUGPQLIMDM
        ELSE
          DO JLEV=1,NFLEVL
            ZFTDAT(:)=SPT(JLEV,:)
            CALL SUGPQLIMSM(ZFTDAT,SPSP,JLEV)
          ENDDO
        ENDIF
      ELSE

!*    4.2   OVERWRITE ZSQREF BY THE HUMIDITY INCREMENT AT LEVEL I.
!*          ZSQREF CONTAINS NOW THE CORRECTION TERM
!*          ZSTREF CONTAINS THE REFERENCE LEVEL TEMPERATURE

        IF (LLCOR) THEN
          ZSQREF(:)=SPQ(ILEVI+1,:)-ZSQREF(:)
          ZSTREF(:)=SPT(ILEVI+1,:)
          ALLOCATE(ZSPGP0(NBDYSZ))
          ALLOCATE(ZFQDAT(NSPEC2))

          IF (LMESSP) THEN
            CALL SPEREEDM(1,1,SPSP,ZSPGP0)
          ELSE
            CALL SPEREESM(1,1,SPSP,ZSPGP0)
            DO JGL=1,NDGL
              ZSPGP0(0+NSTAGP(JGL)) = ZSPGP0(NLOEN(JGL)+NSTAGP(JGL))
              ZSPGP0(NLOEN(JGL)+1+NSTAGP(JGL)) = ZSPGP0(1+NSTAGP(JGL))
              ZSPGP0(NLOEN(JGL)+2+NSTAGP(JGL)) = ZSPGP0(2+NSTAGP(JGL))
            ENDDO
          ENDIF

          DO JLEV=1,NFLEVG
            ZFTDAT(:)=SPT(JLEV,:)
            ZFQDAT(:)=SPQ(JLEV,:)
            ZZSQOLD(:)=ZSQOLD(JLEV,:)

!*    4.3   Modify spectral q so that RH is between 0 and 1 (+ smoothing above 375).

            IF (LMESSP) THEN
              CALL SUSPQLIMDM(ZFTDAT,ZFQDAT,ZSPGP0,ZSQREF,
     &                        ZSTREF,ZZSQOLD,JLEV,ILEVI)
            ELSE
              CALL SUSPQLIMSM(ZFTDAT,ZFQDAT,ZSPGP0,ZSQREF,
     &                        ZSTREF,ZZSQOLD,JLEV,ILEVI)
            ENDIF
            SPQ(JLEV,:)=ZFQDAT(:)
          ENDDO
          DEALLOCATE(ZSPGP0)
          DEALLOCATE(ZFQDAT)
          DEALLOCATE(ZZSQOLD)
          DEALLOCATE(ZSQREF)
          DEALLOCATE(ZSTREF)
        ENDIF
      ENDIF

!*    4.4   Convert to RT from T, if necessary.

      LSPRT = LLSPRT
      IF(LSPRT) THEN
        IF( LMESSP )THEN
          CALL SPECRTDM(0)
        ELSE
          CALL SPECRTSM(0)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*    5.    INITIALISE  nmi(BG-HR+delta X), delta X=AN-BG (LR)
!           otherwise SPA3/SPA2 contains already what we want.
!           --------------------------------------------------

      IF(LADJORO) THEN
        ITNMI=NITNMI
        NITNMI=2
        CALL CMAC
        NITNMI=ITNMI
      ENDIF  

!     ------------------------------------------------------------------
!*    6.    SUM-UP BG-HR + NMITL(delta X)
!                = BG-HR + NMI(BG-HR + delta X)-NMI(BG-HR) 
!           (i.e. we linearize in the vicinity of BG-HR)    
!           ----------------------------------------------

!*    6.1   READ NMI(BG-HR)

      IF (LLINMEM) THEN
        ZPA3(:,:,:)=ZZPA3(:,:,:,2)
        IF (NPSP.EQ.1) ZPA2(:,:)  =ZZPA2(:,:,2)
      ELSE
        CALL RDSPBUF(ZPA3,ZPA2,2)
      ENDIF

!*    6.2   COMPUTE NMI(BG-HR + delta X)-NMI(BG-HR)

      ZPA3(:,:,:)=SPA3(:,:,:)-ZPA3(:,:,:)
      IF (NPSP.EQ.1) ZPA2(:,:)  =SPA2(:,:)  -ZPA2(:,:)

!*    6.3   COMPUTE Xa = BG-HR + NMI(BG-HR + delta X)-NMI(BG-HR)

      IF (LLINMEM) THEN
        SPA3(:,:,:)=ZZPA3(:,:,:,1)
        IF (NPSP.EQ.1) SPA2(:,:)  =ZZPA2(:,:,1)
      ELSE
        CALL RDSPBUF(SPA3,SPA2,1)
      ENDIF
      
      SPA3(:,:,:)=SPA3(:,:,:)+ZPA3(:,:,:)
      IF (NPSP.EQ.1) SPA2(:,:)  =SPA2(:,:)  +ZPA2(:,:)


!     ------------------------------------------------------------------
!*    7.    Finished
!           --------

      WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES AN'
      CALL SPNORM(0)
      IF (LGPQ.OR.LGPO3) THEN
        CALL GPNORM2(NFGPUA,1,NFGPUA,NIOGPUA,GPUABUF,NLENGUB,NSTAGUB
     &              ,LIOGPUA,NPCKFGU,NEXPBGU)
      ENDIF

      IF (LLINMEM) THEN
        DEALLOCATE(ZZPA3)
        DEALLOCATE(ZZPA2)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'ZZPA3    '
          WRITE(NULOUT,9991) 'ZZPA2    '
        ENDIF
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE RDFPINC
