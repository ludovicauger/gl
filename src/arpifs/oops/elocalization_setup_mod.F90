MODULE ELOCALIZATION_SETUP_MOD

    USE PARKIND1        , ONLY : JPIM, JPRB
    USE YOMHOOK         , ONLY : LHOOK, DR_HOOK
    USE YOMVERT         , ONLY : VP00
    USE YOMMP0          , ONLY : NPRCIDS,MYSETW,MYSETV,NPROC,NPRTRW,NPRTRV,MYPROC
    USE YOMLUN          , ONLY : NULOUT
    USE YOMTAG          , ONLY : MTAGFCE
    USE YOMCST          , ONLY : RATM
    USE LOCALIZATION_DATA_MOD, ONLY : DEF_LOC, DOMAIN_DECOMPOSITION
    USE LOCALIZATION_MOD, ONLY : LOCALIZATION_NORM_SETUP, GASPARI_COHN
    USE RECURSIVE_FILTER_MOD, ONLY : CALCRECFALPHA
    USE MPL_MODULE      , ONLY : MPL_SEND, MPL_RECV
    USE MYSENDSET_MOD

    PUBLIC :: ELOCALIZATION_SETUP

CONTAINS
    !--------------------------------------------------------------------------------------
    SUBROUTINE ELOCALIZATION_SETUP(SELF)

        !**** *ELOCALIZATION_SETUP* - Prepare coefficients for localization
        ! Wrapping routine to choose between spectral and gridpoint setups

        !     Modifications :
        !     ---------------
        !     T. Montmerle, nov 2016. Apply normalization
        !     Y. Michel, nov 2016. Distangle horizontal from vertical aspects.
        !     ---------------------------------------------

        IMPLICIT NONE
        TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF

        REAL(KIND=JPRB) :: ZHOOK_HANDLE

        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------

        !* allocate normalization factors per level
        !* (such that you may comment the call to LOCALIZATION_NORM_SETUP below)
        !* ------------------------------------------------------------
        SELF%NFLEVGP1=SELF%GEOM%YRDIMV%NFLEVG+1
        ALLOCATE (SELF%NORM(1:SELF%NFLEVGP1))
        SELF%NORM(:) = 1.0_JPRB
        ALLOCATE (SELF%NORM_SQRT(1:SELF%NFLEVGP1))
        SELF%NORM_SQRT(:) = 1.0_JPRB
        !* ------------------------------------------------------------
        IF (SELF%TYPE==1) THEN
            !* Spectral localization, vertical by explicit matrix
            CALL ELOCALIZATION_SETUP_SPHORZ(SELF)
            CALL ELOCALIZATION_SETUP_SPVERT(SELF)
        ELSEIF (SELF%TYPE==2) THEN
            ! Gridpoint localization, vertical by deformed recursive filters
            CALL ELOCALIZATION_SETUP_GPHORZ(SELF)
            CALL ELOCALIZATION_SETUP_GPVERT(SELF)
        ELSE
            CALL ABOR1('UNKNOWN LOCALIZATION MODEL')
        ENDIF
        !* ------------------------------------------------------------
        !* Computation of normalization factors per level
        !* ------------------------------------------------------------
        CALL LOCALIZATION_NORM_SETUP(SELF)
        !IF (SELF%TYPE==2) THEN
        ! Needed because with the RF, B and B^1/2*B^T/2 are not exactly equal
        !  CALL LOCALIZATION_NORM_SETUP(SELF,LSQRT=.TRUE.)
        !ELSE
        SELF%NORM_SQRT(:) = SQRT(SELF%NORM(:))
        !END IF

        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
    END SUBROUTINE ELOCALIZATION_SETUP

    !--------------------------------------------------------------------------------------
    SUBROUTINE ELOCALIZATION_SETUP_SPVERT(SELF)

        !**** *ELOCALIZATION_SETUP_SPVERT* - Setup localization

        !     Purpose. Setup vertical covariances for localization 1 in LAM
        !     --------
        !     Interface. CALL ELOCALIZATION_SETUP_SPVERT(...)
        !     ----------
        !     Author :
        !     --------
        !     T. Montmerle, nov 2014

        !     Modifications :
        !     ---------------
        !     Y. Michel, jan 2015. Reads objective localization matrix, optional
        !     Y. Michel, nov 2016. Split vertical from horizontal aspects.
        !     ------------------------------------------------------------------

        IMPLICIT NONE

        TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF

        !     ------------------------------------------------------------------
        LOGICAL :: LLEVI,LLEVN,LLEVZ,L_EXIST

        REAL(KIND=JPRB) :: Z, ZHOOK_HANDLE
        REAL(KIND=JPRB) :: ZLOGP(SELF%NFLEVGP1)
        REAL(KIND=JPRB) :: ZALPHA,ZTRUNC
        REAL(KIND=JPRB) :: ZVAR,ZVARTOT

        INTEGER(KIND=JPIM) :: J1,J2,ILEVCHK

#include "eigenmd.intfb.h"

        !     ------------------------------------------------------------------
        CALL GSTATS(1928,0)

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_SPVERT',0,ZHOOK_HANDLE)

        WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_SPVERT"
        ILEVCHK=60

        ! ------------------------------------------------------------------
        ! Compute the vertical correlation matrices
        ! ------------------------------------------------------------------
        WRITE(NULOUT,*) "     Vertical localization..."

        ALLOCATE (SELF%EVALS(SELF%NFLEVGP1))
        ALLOCATE (SELF%EVECS(SELF%NFLEVGP1,SELF%NFLEVGP1))
        ALLOCATE (SELF%VLOCOR(SELF%NFLEVGP1,SELF%NFLEVGP1))

        ! CHOOSE BETWEEN LOGP AND OBJECTIVE LOCALIZATION
        INQUIRE(FILE=SELF%CLFILE_V,EXIST=L_EXIST)
        !---------------------------------------------------------
        IF (L_EXIST) THEN
            ! READ ASCII FILE CONTAINING LOCALIZATION
            WRITE(NULOUT,*) 'WILL USE OBJECTIVE LOCALIZATION'
            WRITE(NULOUT,*) 'READ ASCII FILE CONTAINING LOCALIZATION: ',TRIM(SELF%CLFILE_V)
            OPEN(UNIT=60,FILE=TRIM(SELF%CLFILE_V),FORM='FORMATTED')
            DO J1=1,SELF%NFLEVGP1
                READ(60,*) (SELF%VLOCOR(J1,J2),J2=1,SELF%NFLEVGP1)
            ENDDO
            CLOSE(60)
            WRITE(NULOUT,*) "=> Values with level ",ILEVCHK
            DO J1=1,SELF%NFLEVGP1
                WRITE(NULOUT,*) J1,SELF%VLOCOR(J1,ILEVCHK)
            ENDDO
        ELSE
            ! LOGP APPROACH
            WRITE(NULOUT,*) 'WILL USE LOGP LEVELS'
            DO J1=1,SELF%GEOM%YRDIMV%NFLEVG
                ZLOGP(J1) = LOG(SELF%GEOM%YRSTA%STPRE(J1))
            ENDDO
            ZLOGP(SELF%NFLEVGP1)=LOG(VP00)
            WRITE(NULOUT,*) "=> Values with level ",ILEVCHK," (lev,logP,VLOCOR)"
            DO J1=1,SELF%NFLEVGP1
                DO J2=1,SELF%NFLEVGP1
                    Z = REAL(ABS(ZLOGP(J2)-ZLOGP(J1)), JPRB)
                    CALL GASPARI_COHN(Z, SELF%VLENGTH, SELF%VLOCOR(J1,J2))
                ENDDO
                WRITE(NULOUT,*) J1,ZLOGP(J1),SELF%VLOCOR(J1,ILEVCHK)
            ENDDO
        ENDIF

        ! Load Eigenvalues and eigenvectors correl matrices into arrays
        CALL EIGENMD(SELF%VLOCOR,SELF%EVECS,SELF%EVALS,SELF%NFLEVGP1,LLEVI,LLEVN,LLEVZ)
        IF (LLEVI) CALL ABOR1(' ELOCALIZATION_SETUP_SPVERT: ABOR1 because EIGNMD')

        ! REGULARIZE MATRIX TO MAKE IT POSITIVE (AT LEAST)
        SELF%EVALS = SQRT(MAX(0.0_JPRB,SELF%EVALS))

        ! Plot the percentage of remaining variance
        ZVARTOT=0.0_JPRB
        ZVAR=0.0_JPRB
        DO J1=1,SELF%NFLEVGP1
          ZVARTOT=ZVARTOT + SELF%EVALS(J1)
          IF (J1.LE.CEILING(SELF%NFLEVGP1/3.0_JPRB)) ZVAR = ZVAR + SELF%EVALS(J1)
        ENDDO
        WRITE(NULOUT,*) "PERCENTAGE OF REMAINING VARIANCE FOR VERTICAL LOC: ",ZVAR/ZVARTOT

        WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_SPVERT"

        CALL GSTATS(1928,1)

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_SPVERT',1,ZHOOK_HANDLE)

    END SUBROUTINE ELOCALIZATION_SETUP_SPVERT

    !------------------------------------------------------------------------------
    SUBROUTINE ELOCALIZATION_SETUP_SPHORZ(SELF)

        !**** *ELOCALIZATION_SETUP_SPHORZ* - Setup localization

        !     Purpose. Setup horizontal powerspectrum for localization 1,3 in LAM
        !     --------
        !     Interface. CALL ELOCALIZATION_SETUP_SPHORZ(...)
        !     ----------
        !     Author :
        !     --------
        !     T. Montmerle, nov 2014

        !     Modifications :
        !     ---------------
        !     Y. Michel, jan 2015. Reads objective localization matrix, optional
        !     Y. Michel, nov 2016. Split vertical from horizontal aspects.
        !     ------------------------------------------------------------------

        IMPLICIT NONE

        TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF

        !     ------------------------------------------------------------------
        REAL(KIND=JPRB) :: Z, ZHOOK_HANDLE
        REAL(KIND=JPRB) :: ZLOC(SELF%GEOM%YRDIM%NDLON,SELF%GEOM%YRDIM%NDGLG), ZZLOC(SELF%GEOM%YRGEM%NGPTOT)
        REAL(KIND=JPRB) :: ZZLOCSP(SELF%GEOM%YRDIM%NSPEC2)
        REAL(KIND=JPRB) :: ZALPHA,ZTRUNC

        INTEGER(KIND=JPIM) :: ILEV, JN, JGL, II, JM
        INTEGER(KIND=JPIM) :: JPROC,ISENDSETA,IBFLEN,IMSGLEN,IRECV,ISEND,ITAG
        INTEGER(KIND=JPIM) :: ILEVCHK, JKSTAR

#include "ereespe.intfb.h"
#include "efill_isotropic.intfb.h"
#include "set2pe.intfb.h"
#include "fkstar.func.h"

        !     ------------------------------------------------------------------
        CALL GSTATS(1928,0)

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_SPHORZ',0,ZHOOK_HANDLE)
        ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDMP=>SELF%GEOM%YRMP, &
            & YDLAP=>SELF%GEOM%YRLAP,YDLEP=>SELF%GEOM%YRELAP,YDGEM=>SELF%GEOM%YRGEM,YDEGEO=>SELF%GEOM%YREGEO)
            ASSOCIATE(NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX,NDGLG=>YDDIM%NDGLG,NDLON=>YDDIM%NDLON, &
                & NPROCM=>YDMP%NPROCM,NGPTOT=>YDGEM%NGPTOT,EDELY=>YDEGEO%EDELY)

                WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_SPHORZ"

                ALLOCATE(SELF%HLOCOR(0:NSMAX,SELF%NFLEVGP1))
                SELF%HLOCOR = 0.0_JPRB
                ZLOC = 0.0_JPRB
                ZZLOC= 0.0_JPRB

                DO ILEV=1,SELF%NFLEVGP1
                    IF (ILEV .EQ. ILEVCHK) WRITE(NULOUT,*) "=> Type : Gaspari Cohn defined in GP space"
                    ! Localization function defined up to NDGLG/2 to ensure
                    ! correct bi-periodisation in EFILL_ISOTROPIC
                    DO JGL=1,NDGLG/2
                        Z = REAL(JGL-1_JPIM)*EDELY
                        CALL GASPARI_COHN(Z, SELF%HLENGTHS(ILEV), ZLOC(1,JGL))
                        IF (ILEV.EQ.ILEVCHK) WRITE(NULOUT,*) JGL,ZLOC(1,JGL)
                    ENDDO
                    ! Make it isotropic
                    CALL EFILL_ISOTROPIC(SELF%GEOM,YDLAP%NVALUE,YDLEP%MVALUE,1,1, &
                        &  NDLON,NGPTOT,ZLOC(1,:),ZZLOC,'GP')
                    ! Convert to spectral space
                    CALL EREESPE(SELF%GEOM,1,1,ZZLOCSP,ZZLOC)
                    IBFLEN=NSMAX+1
                    ITAG=MTAGFCE
                    ! proc 1 has the full spectrum from 0 to NSMAX locally
                    IF (MYSETW==NPROCM(0)) THEN
                        II=1
                        DO JN=0,NSMAX
                            JM=0
                            JKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
                            SELF%HLOCOR(JKSTAR,ILEV)=SELF%HLOCOR(JKSTAR,ILEV)+ZZLOCSP(II)
                            II=II+4
                        ENDDO
                        ! Ensure positivity
                        DO JN=0,NSMAX
                            SELF%HLOCOR(JN,ILEV)=MAX(0.0_JPRB,SELF%HLOCOR(JN,ILEV))
                            SELF%HLOCOR(JN,ILEV)=SQRT(SELF%HLOCOR(JN,ILEV))
                        ENDDO
                        ! Send to the others
                        DO JPROC=1,NPRTRW-1
                            ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JPROC)
                            CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
                            CALL MPL_SEND(SELF%HLOCOR(:,ILEV),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
                                &    CDSTRING='ELOCALIZATION:')
                        ENDDO
                    ELSE
                        CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
                        CALL MPL_RECV(SELF%HLOCOR(:,ILEV),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
                            &   KOUNT=IMSGLEN,CDSTRING='ELOCALIZATION:')
                        IF (IMSGLEN/=IBFLEN) CALL ABOR1('ELOCALIZATION : RECEIVED'//&
                            &   ' MESSAGE LENGTH OF WRONG SIZE')
                    ENDIF
                ENDDO
                WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_SPHORZ"

            END ASSOCIATE
        END ASSOCIATE
        !---------------------------------------------------------
        CALL GSTATS(1928,1)
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_SPHORZ',1,ZHOOK_HANDLE)

    END SUBROUTINE ELOCALIZATION_SETUP_SPHORZ
    !     ------------------------------------------------------------------
    !**** *ELOCALIZATION_SETUP_GPHORZ*
    !
    !     Purpose. Prepare coefficients for gridpoint localization in LAM
    !     --------
    !     Interface. CALL ELOCALIZATION_SETUP_GPHORZ(...)
    !     ----------
    !     Author :
    !     --------
    !     Y. Michel, dec 2014
    !
    !     Modifications :
    !     ---------------
    !      Y. Michel, Jan 2015. Allow for varying horizontal scales on the vertical.
    !      Y. Michel, May 2015. Consider Ps as first level of T.
    !      Y. Michel, Nov 2016. Specify number of passes and order.
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_SETUP_GPHORZ(SELF)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF
        !* Local variables
        REAL(KIND=JPRB)    :: ZHOOK_HANDLE
        REAL(KIND=JPRB)    :: ZSCALING
        INTEGER(KIND=JPIM) :: JO,JL
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPHORZ',0,ZHOOK_HANDLE)

        ASSOCIATE(EDELY=>SELF%GEOM%YREGEO%EDELY)

            !* ------------------------------------------------------------
            WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_GPHORZ"
            ! setup order to 1, to allow large localizations
            SELF%INORDERH=3
            IF (SELF%TYPE==2) THEN
                SELF%INPASSESH=1
            ELSEIF (SELF%TYPE==3) THEN
                SELF%INPASSESH=2
            ENDIF
            ALLOCATE(SELF%ALPHAH(SELF%INORDERH,SELF%NFLEVGP1))
            ALLOCATE(SELF%MATGH(SELF%INORDERH,SELF%INORDERH,SELF%NFLEVGP1))
            ALLOCATE(SELF%ALPHAH_SQRT(SELF%INORDERH,SELF%NFLEVGP1))
            ALLOCATE(SELF%MATGH_SQRT (SELF%INORDERH,SELF%INORDERH,SELF%NFLEVGP1))

            !* ------------------------------------------------------------
            ! CONVERT KM TO GP UNITS
            !* ------------------------------------------------------------
            IF (SELF%TYPE==2) THEN
                SELF%HLENGTHS(:) = SELF%HLENGTHS(:)/EDELY
            ELSEIF (SELF%TYPE==3) THEN
                ! Horizontal loc is called twice, so the factor SQRT(2)
                SELF%HLENGTHS(:) = SELF%HLENGTHS(:)/EDELY/SQRT(2.0_JPRB)
            ENDIF
            !* ------------------------------------------------------------
            ! CALCULATE COEFFICIENTS
            !* ------------------------------------------------------------
            ! for B formulation
            WRITE(NULOUT,*) " Coefficients for B formulation... "
            ZSCALING=1.0_JPRB/SQRT(REAL(SELF%INPASSESH,JPRB))
            DO JL=1,SELF%NFLEVGP1
                WRITE(NULOUT,*) 'SELF%HLENGTHS(',JL,') in GP =',SELF%HLENGTHS(JL)
                CALL CALCRECFALPHA(SELF%HLENGTHS(JL)*ZSCALING,&
                    &    SELF%ALPHAH(:,JL),SELF%MATGH(:,:,JL))
                WRITE(NULOUT,*) 'ALPHA=     ',(SELF%ALPHAH(JO,JL),JO=1,SELF%INORDERH)
            ENDDO
            ! for B^1/2 formulation
            WRITE(NULOUT,*) " Coefficients for B^1/2 formulation... "
            ZSCALING=1.0_JPRB/SQRT(2.0_JPRB*REAL(SELF%INPASSESH,JPRB))
            DO JL=1,SELF%NFLEVGP1
                WRITE(NULOUT,*) 'SELF%HLENGTHS(',JL,') in GP =',SELF%HLENGTHS(JL)
                CALL CALCRECFALPHA(SELF%HLENGTHS(JL)*ZSCALING, &
                   &  SELF%ALPHAH_SQRT(:,JL),SELF%MATGH_SQRT(:,:,JL))
                WRITE(NULOUT,*) 'ALPHA_SQRT=',(SELF%ALPHAH_SQRT(JO,JL),JO=1,SELF%INORDERH)
            ENDDO
            !* ------------------------------------------------------------
            ! CALL SETUP OF DOMAIN DECOMPOSITION
            !* ------------------------------------------------------------
            CALL ELOCALIZATION_SETUP_GPDD(SELF%MPI,SELF%GEOM,SELF%NFLEVGP1)
            !* ------------------------------------------------------------
            ! CALL SETUP OF FLOW DEPENDENT HORIZONTAL LOCALIZATION (optional)
            !To be eventually imported from MF cy43+
            !* ------------------------------------------------------------
            !IF (SELF%L_FLOWDEP_HZLOC) CALL ELOCALIZATION_SETUP_GP_HZFLOWDEP(SELF)
            !* ------------------------------------------------------------
            WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_GPHORZ"

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPHORZ',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------


    END SUBROUTINE ELOCALIZATION_SETUP_GPHORZ

    !     ------------------------------------------------------------------
    !**** *ELOCALIZATION_SETUP_GPDD*
    !
    !     Purpose. Prepare parallel domain decomposition
    !              for RF gridpoint localization in LAM using MPI
    !              Setup buffer sizes
    !     --------
    !     Interface. CALL ELOCALIZATION_SETUP_GPDD(...)
    !     ----------
    !     Author :
    !     --------
    !     Y. Michel, Nov 2016
    !
    !     Modifications :
    !     ---------------
    !     Jan 2017 : allocate only if necessary, distangle from TPM
    !     Mars 2017 : change arguments for different MPI decompositions, geometries, levels.
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_SETUP_GPDD(DMPI,GEO,KLEVELS)

        USE GEOMETRY_MOD    , ONLY : GEOMETRY

        IMPLICIT NONE
        !* Arguments
        TYPE(DOMAIN_DECOMPOSITION)     ,INTENT(INOUT) :: DMPI
        TYPE(GEOMETRY)                 ,INTENT(IN)    :: GEO
        INTEGER(KIND=JPIM)             ,INTENT(IN)    :: KLEVELS
        !* Local variables
        REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
        INTEGER(KIND=JPIM)                :: IDLON_FS,ILPROC,JPROC
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPDD',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------

        !* Test over decomposition type
        !* ------------------------------------------------------------
        IF (NPRTRV>1) CALL ABOR1('B-LEVEL DECOMPOSITION NOT CODED YET')
        !* ------------------------------------------------------------
        !* Gather information about the varying size of lat bands
        !* ------------------------------------------------------------
        WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_GPDD, KLEVELS=",KLEVELS
        IF (.NOT. ALLOCATED(DMPI%NDLAT_FS)) ALLOCATE(DMPI%NDLAT_FS(NPROC))
        IF (.NOT. ALLOCATED(DMPI%NLENGLAT)) ALLOCATE(DMPI%NLENGLAT(NPROC))
        !* Guess from local NGPTOT (i.e. YRGEM%NGPTOTL), multiple of NDLON
        DO JPROC=1,NPROC
            DMPI%NDLAT_FS(JPROC)=GEO%YRGEM%NGPTOTL(JPROC,1)/GEO%YRDIM%NDLON
            DMPI%NLENGLAT(JPROC)=DMPI%NDLAT_FS(JPROC)*GEO%YRDIM%NDLSUR
        ENDDO
        WRITE(NULOUT,*) 'NDLAT_FS=',DMPI%NDLAT_FS
        WRITE(NULOUT,*) 'NLENGLAT=',DMPI%NLENGLAT
        !* ------------------------------------------------------------
        !* Setup longitudinal decomposition
         !* ------------------------------------------------------------
        IF (.NOT. ALLOCATED(DMPI%NDLON_FS)) ALLOCATE(DMPI%NDLON_FS(NPROC))
        IF (.NOT. ALLOCATED(DMPI%NLENGLON)) ALLOCATE(DMPI%NLENGLON(NPROC))
        !* This is maximum number of longitudes in a band
        IDLON_FS=1+GEO%YRDIM%NDLSUR/NPROC
        !* Solve for grid distribution (NPROC-L)*ILON_FS+L*(ILON_FS-1)=NDLSUR
        ILPROC=NPROC*IDLON_FS-GEO%YRDIM%NDLSUR
        IF (ILPROC<=0 .OR. ILPROC>NPROC) THEN
            CALL ABOR1('ELOCALIZATION_SETUP_GPDD :: SETUP LONGITUDINAL DOMAIN DECOMPOSITION')
        ENDIF
        DMPI%NDLON_FS(:)=IDLON_FS
        DMPI%NDLON_FS((NPROC-ILPROC+1):NPROC)=IDLON_FS-1
        DO JPROC=1,NPROC
            DMPI%NLENGLON(JPROC)=DMPI%NDLON_FS(JPROC)*GEO%YRDIM%NDGLG
        ENDDO
        WRITE(NULOUT,*) 'NDLON_FS=',DMPI%NDLON_FS
        WRITE(NULOUT,*) 'NLENGLON=',DMPI%NLENGLON
        !* ------------------------------------------------------------
        !* Prepare sent counts (size of sent rectangles)
        !* ------------------------------------------------------------
        IF (.NOT. ALLOCATED(DMPI%JSENDCOUNTS)) ALLOCATE(DMPI%JSENDCOUNTS(NPROC))
        IF (.NOT. ALLOCATED(DMPI%JSENDDISPL)) ALLOCATE(DMPI%JSENDDISPL(NPROC))
        DO JPROC=1,NPROC
            DMPI%JSENDCOUNTS(JPROC)=KLEVELS*DMPI%NDLAT_FS(MYPROC)*DMPI%NDLON_FS(JPROC)
        ENDDO
        !* ------------------------------------------------------------
        !* Prepare sent displ, this is just the cumulated sum
        !* as we will take care of sending continous data (in EHORIZONTAL_LOC_GP)
        !* ------------------------------------------------------------
        DMPI%JSENDDISPL(:)=0
        DO JPROC=2,NPROC
            DMPI%JSENDDISPL(JPROC)=DMPI%JSENDDISPL(JPROC-1)+DMPI%JSENDCOUNTS(JPROC-1)
        ENDDO
        WRITE(NULOUT,*) 'JSENDCOUNTS=',DMPI%JSENDCOUNTS
        !* ------------------------------------------------------------
        !* Prepare recv counts (size of received rectangles)
         !* ------------------------------------------------------------
        IF (.NOT. ALLOCATED(DMPI%JRECVCOUNTS)) ALLOCATE(DMPI%JRECVCOUNTS(NPROC))
        IF (.NOT. ALLOCATED(DMPI%JRECVDISPL)) ALLOCATE(DMPI%JRECVDISPL(NPROC))
        DO JPROC=1,NPROC
            DMPI%JRECVCOUNTS(JPROC)=KLEVELS*DMPI%NDLON_FS(MYPROC)*DMPI%NDLAT_FS(JPROC)
        ENDDO
        !* ------------------------------------------------------------
        !* Prepare recv displ, this is just the cumulated sum
        !* as we will take care of sending continous data (in EHORIZONTAL_LOC_GP)
        !* ------------------------------------------------------------
        DMPI%JRECVDISPL(:)=0
        DO JPROC=2,NPROC
            DMPI%JRECVDISPL(JPROC)=DMPI%JRECVDISPL(JPROC-1)+DMPI%JRECVCOUNTS(JPROC-1)
        ENDDO
        WRITE(NULOUT,*) 'JRECVCOUNTS=',DMPI%JRECVCOUNTS
        WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_GPDD"

        !     ------------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPDD',1,ZHOOK_HANDLE)
      !     ------------------------------------------------------------------
    END SUBROUTINE ELOCALIZATION_SETUP_GPDD

    !     ------------------------------------------------------------------
    !
    !**** *ELOCALIZATION_SETUP_GPVERT* -
    !
    !     Purpose. Prepare for vertical localization
    !     --------
    !     Interface. CALL ELOCALIZATION_SETUP_GPVERT(...)
    !     ----------
    !     Author :
    !     --------
    !     Y. Michel, Jan 2015
    !
    !     Modifications :
    !     ---------------
    !      Y. Michel, May 2015. Consider Ps as first level of T.
    !      Y. Michel, Nov 2016. Specify number of passes and order.
    !                           Use of vertical loc. lengthscale from file.
    !      Y. Michel, Mars 2017. Treat 2D variable separate or together with 3D
    !     ------------------------------------------------------------------

   SUBROUTINE ELOCALIZATION_SETUP_GPVERT(SELF)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF
        !* Variables
        REAL(KIND=JPRB)    :: ZHOOK_HANDLE
        INTEGER(KIND=JPIM) :: J1,J2,JO,JLEVELS
        LOGICAL            :: L_EXIST
        !* Full vertical grid variables
        REAL(KIND=JPRB), ALLOCATABLE  :: ZLOGP(:)
        REAL(KIND=JPRB), ALLOCATABLE  :: ZLENV(:)
        REAL(KIND=JPRB), ALLOCATABLE  :: ZALPHAV(:), ZMATGV(:,:), ZDEFV(:)
        !* ------------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPVERT',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------------

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NPROMA=>SELF%GEOM%YRDIM%NPROMA, &
            &   NGPBLKS=>SELF%GEOM%YRDIM%NGPBLKS)

            !* ------------------------------------------------------------------
            !* Setup number of vertical levels
            IF (SELF%L_VERT_LOC_PS) THEN
                JLEVELS=NFLEVG+1
            ELSE
                JLEVELS=NFLEVG
            ENDIF
            !* Allocate
            ALLOCATE(ZLOGP(JLEVELS))
            ALLOCATE(ZLENV(JLEVELS))
            !* ------------------------------------------------------------------
            ! VERTICAL LOCALIZATION WITH RECURSIVE FILTERS
            !* ------------------------------------------------------------------
            WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_GPVERT"
            SELF%INPASSESV=2
            IF (SELF%TYPE==2) THEN
                SELF%INORDERV=1
            ELSEIF (SELF%TYPE==3) THEN
                SELF%INORDERV=1
            ELSE
                CALL ABOR1('ELOCALIZATION_SETUP_GPVERT:: LOCALIZATION SHOULD BE 2 OR 3')
            ENDIF
            !* Allocate
            ALLOCATE(ZALPHAV(SELF%INORDERV))
            ALLOCATE(ZMATGV(SELF%INORDERV,SELF%INORDERV))
            ALLOCATE(ZDEFV(JLEVELS))
            !* ------------------------------------------------------------------
            ! CHOOSE BETWEEN LOGP DEFORMATION AND DEFORMATION FROM LOCALIZATION
            !* ------------------------------------------------------------------
            INQUIRE(FILE=SELF%CLFILE_V,EXIST=L_EXIST)
            !* ------------------------------------------------------------------
            IF (L_EXIST) THEN
                !*---------------------------------------------------
                ! READ ASCII FILE CONTAINING LOCALIZATION
                !*---------------------------------------------------
                WRITE(NULOUT,*) 'WILL USE OBJECTIVE LOCALIZATION'
                WRITE(NULOUT,*) 'READ ASCII FILE CONTAINING LOCALIZATION: ',TRIM(SELF%CLFILE_V)
                OPEN(UNIT=60,FILE=TRIM(SELF%CLFILE_V),FORM='FORMATTED')
                DO J1=1,JLEVELS
                    READ(60,*) ZLENV(J1)
                ENDDO
                CLOSE(60)
                WRITE(NULOUT,*) "VERTICAL LOCALIZATION LENGTHSCALE"
                DO J1=1,JLEVELS
                    WRITE(NULOUT,*) J1,ZLENV(J1)
                ENDDO
                !*---------------------------------------------------
                IF (SELF%TYPE==2) THEN
                    SELF%VLENGTH=SUM(ZLENV)/REAL(JLEVELS,JPRB)/2.0_JPRB
                ELSEIF (SELF%TYPE==3) THEN
                    SELF%VLENGTH=SUM(ZLENV)/REAL(JLEVELS,JPRB)/SQRT(2.0_JPRB)
                ENDIF
                !*---------------------------------------------------
                WRITE(NULOUT,*) 'SELF%VLENGTH in GP =',SELF%VLENGTH
                CALL CALCRECFALPHA(SELF%VLENGTH/SQRT(REAL(SELF%INPASSESV,JPRB)),&
                    &  ZALPHAV,ZMATGV)
                WRITE(NULOUT,*) 'ALPHA=',(ZALPHAV(JO),JO=1,SELF%INORDERV)
                !*---------------------------------------------------
                ! COMPUTE DEFORMATION FROM VERTICAL LENGTH-SCALE
                !*---------------------------------------------------
                DO J1=1,JLEVELS
                    ZDEFV(J1)=1.0/ZLENV(J1)
                ENDDO
                ! INTEGRATE (CUMULATED SUM)
                DO J1=2,JLEVELS
                    ZDEFV(J1)=ZDEFV(J1)+ZDEFV(J1-1)
                ENDDO
                ! NORMALIZE (IMPOSE BOUNDARY CONDITIONS)
                DO J1=1,JLEVELS
                    ZDEFV(J1)=(ZDEFV(J1)-ZDEFV(1))/(ZDEFV(JLEVELS)-ZDEFV(1))
                ENDDO
            ELSE
                !----------------------------------------------------
                ! CONVERT logP TO GP UNITS
                !----------------------------------------------------
                IF (SELF%TYPE==2) THEN
                    SELF%VLENGTH=SELF%VLENGTH*NFLEVG/LOG(RATM)
                ELSEIF (SELF%TYPE==3) THEN
                    SELF%VLENGTH=SELF%VLENGTH*NFLEVG/LOG(RATM)*SQRT(2.0_JPRB)
                ENDIF
                !----------------------------------------------------
                WRITE(NULOUT,*) 'SELF%VLENGTH in GP =',SELF%VLENGTH
                CALL CALCRECFALPHA(SELF%VLENGTH/SQRT(REAL(SELF%INPASSESV,JPRB)),&
                    &     ZALPHAV,ZMATGV)
                WRITE(NULOUT,*) 'ALPHA=',(ZALPHAV(JO),JO=1,SELF%INORDERV)
                ! LOGP APPROACH FOR DEFORMATION
                WRITE(NULOUT,*) 'WILL USE LOGP LEVELS'
                DO J1=1,NFLEVG
                    ZLOGP(J1) = LOG(SELF%GEOM%YRSTA%STPRE(J1))
                ENDDO
                IF (SELF%L_VERT_LOC_PS) ZLOGP(NFLEVG+1)=LOG(VP00)
                WRITE(NULOUT,*) "=> Values of log P"
                DO J1=1,JLEVELS
                    WRITE(NULOUT,*) J1,ZLOGP(J1)
                ENDDO
                ! NORMALIZE
                DO J1=1,JLEVELS
                    ZDEFV(J1)=(ZLOGP(J1)-ZLOGP(1))/(ZLOGP(JLEVELS)-ZLOGP(1))
                ENDDO
            ENDIF
            !* ------------------------------------------------------------------
            WRITE(NULOUT,*) "VERTICAL DEFORMATION"
            DO J1=1,JLEVELS
                WRITE(NULOUT,*) ZDEFV(J1), JLEVELS*ZDEFV(J1)
            ENDDO
            !* ------------------------------------------------------------------
            ! STORE GLOBAL ALPHA/MATG/DEF INTO LOCAL/DISTRIBUTED STRUCTURES
            !* ------------------------------------------------------------------
            !* Allocate
            ALLOCATE(SELF%ALPHAV(SELF%INORDERV,NPROMA,NGPBLKS))
            ALLOCATE(SELF%MATGV(SELF%INORDERV,SELF%INORDERV,NPROMA,NGPBLKS))
            ALLOCATE(SELF%DEFV(JLEVELS,NPROMA,NGPBLKS))
            !* Store
            DO JO=1,SELF%INORDERV
                SELF%ALPHAV(JO,:,:)=ZALPHAV(JO)
            ENDDO
            DO J1=1,SELF%INORDERV
                DO J2=1,SELF%INORDERV
                    SELF%MATGV(J1,J2,:,:)=ZMATGV(J1,J2)
                ENDDO
            ENDDO
            DO J1=1,JLEVELS
                SELF%DEFV(J1,:,:)=ZDEFV(J1)
            ENDDO
            !* Deallocate
            DEALLOCATE(ZALPHAV)
            DEALLOCATE(ZMATGV)
            DEALLOCATE(ZDEFV)
            !To be eventually imported from MF cy43+
            !IF (SELF%L_FLOWDEP_VTLOC) CALL ELOCALIZATION_SETUP_GP_VTFLOWDEP(SELF)
            !* ------------------------------------------------------------------
            WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_GPVERT"

        END ASSOCIATE
        !* ------------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SETUP_MOD:ELOCALIZATION_SETUP_GPVERT',1,ZHOOK_HANDLE)
      !* ------------------------------------------------------------------
    END SUBROUTINE ELOCALIZATION_SETUP_GPVERT

END MODULE ELOCALIZATION_SETUP_MOD
