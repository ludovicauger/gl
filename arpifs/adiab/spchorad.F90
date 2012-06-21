SUBROUTINE SPCHORAD(CDCONF,KSTA,KEND,PSPVOR,PSPDIV,PSPT,&
                    &PSPQ,PSPO3,PSPSV,PSPSP,PSPAUX,PSPTALLG)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRLL
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,&
            &NSMAX    ,NUMP     ,LSPQ    ,LSPO3
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,NPRTRV
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,&
            &RDIO3    ,&
            &RDISV    ,RDISP    ,RCORDIT  ,RDHU    ,&
            &TDT      ,LFREIN
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,&
            &RLAPDI   ,RLAPIN
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMNUD   , ONLY : LNUDG

#ifdef DOC
!     ------------------------------------------------------------------

!**** *SPCHORAD* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHORAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  
!                              KSTA    - First column processed
!                              KEND    - Last columns processed
!                              PSPVOR - Vorticity columns
!                              PSPDIV - Divergence columns
!                              PSPT   - Temperature columns
!                              PSPQ   - Humidity columns
!                              PSPO3  - Thermodynamical ozone columns
!                              PSPSV  - Passive Scalar columns
!                              PSPSP  - Surface Pressure
!                              PSPAUX - Auxiliary Fields
!                              PSPTALLG - Temperature for all levels


!     Method.
!     -------
!      SPCHORAD  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETW only,
!                and NFLEVL depends on MYSETV only

!     Externals.
!     ----------
!        MXTURHD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-12-12  Based on spcad.F and spcdm.F plus 
!                               modifications by J.Latour
!        M. Szczech 00-04-18: add horizontal diffusion on thermodynamic ozon
!        K. YESSAD 03-04-16: bug correction in call MXTURHD.

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)     :: KSTA,KEND

! * INPUT/OUTPUT and INPUT (cf. INPUT/OUTPUT in direct code)
REAL_B,INTENT(INOUT)     :: PSPVOR(:,:)
REAL_B,INTENT(INOUT)     :: PSPDIV(:,:)
REAL_B,INTENT(INOUT)     :: PSPT  (:,:)
REAL_B,INTENT(INOUT)     :: PSPQ  (:,:)
REAL_B,INTENT(INOUT)     :: PSPO3 (:,:)
REAL_B,INTENT(INOUT)     :: PSPSV (:,:,:)
REAL_B,INTENT(INOUT)     :: PSPSP (:)
REAL_B,INTENT(INOUT)     :: PSPAUX(:,:,:)
REAL_B,INTENT(IN)        :: PSPTALLG(:,:)

! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZSPX(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
REAL_B :: ZSPY(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
REAL_B,ALLOCATABLE :: ZSPXTG(:,:,:,:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IL, ILEV0, ILL, IM, IN, &
             &INUM_TH, INUM_T, INUM_Q, INUM_O3, &
             &IS0, JLEV,&
             &JLEVG, JLEVL, JMLOC, JN, JSE, JSP, JVAR

! * LOCAL REAL SCALARS:
REAL_B :: ZLAPDI, ZLAPIN

!     ------------------------------------------------------------------

!  ILEV0 is the ordinal of the first level for this processor
!  in the interval 1:NFLEVG

ILEV0=NPTRLL(MYSETV) - 1

!  The use of NVALUE must match the definition in sulap.F
!  NVALUE is the value of N for the index given (1:NSPEC2)

! * Indices for ZSPX and ZSPY (part containing thermodynamic variables):
INUM_TH=1
INUM_T=INUM_TH
IF (LSPQ) THEN
  INUM_TH=INUM_TH+1
  INUM_Q=INUM_TH
ENDIF
IF (LSPO3) THEN
  INUM_TH=INUM_TH+1
  INUM_O3=INUM_TH
ENDIF

!     ------------------------------------------------------------------

IF (NCONF == 1&
   &.OR.NCONF == 131.OR.NCONF == 401 &
   &.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)THEN

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN


!     ------------------------------------------------------------------

!*       3     NUDGING.
!              --------

    IF (CDCONF == 'A'.AND.LNUDG) THEN
      CALL ABOR1('SPCHORAD: NO ADJOINT OF NUDGING' )
    ENDIF

!*       3.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------

    IF (CDCONF == 'A') THEN

      IF (NOPGMR == 0) THEN

!           3.1  Horizontal diffusion on computational sphere.

CALL GSTATS(1035,0)

!$OMP PARALLEL DO PRIVATE(JSP,JLEVG,IN,JVAR)
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP)
          DO JVAR=1,NFPASS
            DO JLEV=1,NFLEVL
              PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)&
               &/(_ONE_+TDT*RDISV(JLEV,IN))
            ENDDO
          ENDDO
          PSPSP(JSP)=PSPSP(JSP)/(_ONE_+TDT*RDISP(IN))
          IF (NPRTRV > 1) THEN
            DO JLEVG=1,NFLEVG
              PSPSP(JSP)=PSPSP(JSP)&
               &+RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSP)*TDT*&
               &RDITG(JLEVG,IN)/(_ONE_+TDT*RDITG(JLEVG,IN))
            ENDDO
          ELSE
            DO JLEVG=1,NFLEVG
              PSPSP(JSP)=PSPSP(JSP)&
               &+RCORDIT(JLEVG)*PSPT(JLEVG,JSP)*TDT*&
               &RDITG(JLEVG,IN)/(_ONE_+TDT*RDITG(JLEVG,IN))
            ENDDO
          ENDIF
          DO JLEV=1,NFLEVL
            IN=NVALUE(JSP)
            PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)/(_ONE_+TDT*RDIVOR(JLEV,IN))
            PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)/(_ONE_+TDT*RDIDIV(JLEV,IN))
            PSPT(JLEV,JSP)=PSPT(JLEV,JSP)/(_ONE_+TDT*RDITG(ILEV0+JLEV,IN))
          ENDDO
          IF(LSPQ) THEN
            DO JLEV=1,NFLEVL
              PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)/(_ONE_+TDT*RDIQ(JLEV,IN))
            ENDDO
          ENDIF
          IF(LSPO3) THEN
            DO JLEV=1,NFLEVL
              PSPO3(JLEV,JSP)=PSPO3(JLEV,JSP)/(_ONE_+TDT*RDIO3(JLEV,IN))
            ENDDO
          ENDIF
        ENDDO
!$OMP END PARALLEL DO

CALL GSTATS(1035,1)


      ELSEIF (NOPGMR == 2) THEN

        IF (NPRTRV > 1) ALLOCATE (ZSPXTG(NFLEVG,0:NSMAX,2,NUMP))

        ILL=NFLEVL*(2+NFTHER+NFPASS)+1

        ZSPX(:,:,:)=_ZERO_
        ZSPY(:,:,:)=_ZERO_

        DO JMLOC=1,NUMP

          IM=MYMS(JMLOC)


!               4.2  Unified horizontal diffusion scheme.

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZSPY(ILL,JN,1)=PSPSP(JSE  )
            ZSPY(ILL,JN,2)=PSPSP(JSE+1)
          ENDDO

          DO JVAR=1,NFPASS
            IL=NFLEVL*(2+NFTHER+JVAR-1)
            DO JLEV=1,NFLEVL
              DO JN=IM,NSMAX
                JSE=NASM0(IM)+2*(JN-IM)
                ZSPY(JLEV+IL,JN,1)=PSPSV(JLEV,JSE  ,JVAR)
                ZSPY(JLEV+IL,JN,2)=PSPSV(JLEV,JSE+1,JVAR)
              ENDDO
            ENDDO
          ENDDO

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZLAPDI=RLAPDI(NVALUE(JSE))
            DO JLEV=1,NFLEVL
              ZSPY(JLEV          ,JN,1)=PSPVOR(JLEV,JSE  )*ZLAPDI
              ZSPY(JLEV          ,JN,2)=PSPVOR(JLEV,JSE+1)*ZLAPDI
              ZSPY(JLEV +  NFLEVL,JN,1)=PSPDIV(JLEV,JSE  )*ZLAPDI
              ZSPY(JLEV +  NFLEVL,JN,2)=PSPDIV(JLEV,JSE+1)*ZLAPDI
              ZSPY(JLEV +(1+INUM_T)*NFLEVL,JN,1)=PSPT  (JLEV,JSE  )
              ZSPY(JLEV +(1+INUM_T)*NFLEVL,JN,2)=PSPT  (JLEV,JSE+1)
              IF (LSPQ) THEN
                ZSPY(JLEV+(1+INUM_Q)*NFLEVL,JN,1)=PSPQ  (JLEV,JSE  )
                ZSPY(JLEV+(1+INUM_Q)*NFLEVL,JN,2)=PSPQ  (JLEV,JSE+1)
              ENDIF
              IF (LSPO3) THEN
                ZSPY(JLEV+(1+INUM_O3)*NFLEVL,JN,1)=PSPO3 (JLEV,JSE  )
                ZSPY(JLEV+(1+INUM_O3)*NFLEVL,JN,2)=PSPO3 (JLEV,JSE+1)
              ENDIF
            ENDDO

!                 Also in the case NPRTRV.GT.1 we have to use the tempe-
!                 ratures from all levels for all coefficients (PSPTALLG)

            DO JLEVG=1,NFLEVG
              IF (NPRTRV > 1) THEN
                ZSPY(ILL,JN,1)=ZSPY(ILL,JN,1)&
                 &+RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSE  )
                ZSPY(ILL,JN,2)=ZSPY(ILL,JN,2)&
                 &+RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSE+1)
              ELSE
                ZSPY(ILL,JN,1)=ZSPY(ILL,JN,1)&
                 &+RCORDIT(JLEVG)*PSPT(JLEVG,JSE  )
                ZSPY(ILL,JN,2)=ZSPY(ILL,JN,2)&
                 &+RCORDIT(JLEVG)*PSPT(JLEVG,JSE+1)
              ENDIF
            ENDDO
          ENDDO

          IS0=NSE0(IM)
          CALL MXTURHD(NSMAX+1-IM,ILL,ILL,-3,.TRUE.,&
           &RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),&
           &ZSPY(1,IM,1),ZSPX(1,IM,1))
          CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.FALSE.,&
           &RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),&
           &ZSPY(1,IM,1),ZSPX(1,IM,1))


          IF (IM > 0) THEN
            CALL MXTURHD(NSMAX+1-IM,ILL,ILL,-3,.TRUE.,&
             &RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),&
             &ZSPY(1,IM,2),ZSPX(1,IM,2))
            CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.FALSE.,&
             &RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),&
             &ZSPY(1,IM,2),ZSPX(1,IM,2))
          ENDIF

          IF (NPRTRV > 1) THEN

!                 Store local diffused temperature values. After the 
!                 loop they are communicated to build up global version

            ZSPXTG(ILEV0+1:ILEV0+NFLEVL,:,:,JMLOC)=&
             &ZSPX((1+INUM_T)*NFLEVL+1:(2+INUM_T)*NFLEVL,:,:)
          ENDIF

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            PSPSP(JSE  )=ZSPX(ILL,JN,1)
            PSPSP(JSE+1)=ZSPX(ILL,JN,2)
          ENDDO

          DO JVAR=1,NFPASS
            IL=NFLEVL*(2+NFTHER+JVAR-1)
            DO JN=IM,NSMAX
              JSE=NASM0(IM)+2*(JN-IM)
              DO JLEV=1,NFLEVL
                PSPSV(JLEV,JSE  ,JVAR)=ZSPX(JLEV+IL,JN,1)
                PSPSV(JLEV,JSE+1,JVAR)=ZSPX(JLEV+IL,JN,2)
              ENDDO
            ENDDO
          ENDDO

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZLAPIN=RLAPIN(JN)
            IF (NPRTRV == 1) THEN
              DO JLEVL=1,NFLEVL
                PSPSP(JSE  )=PSPSP(JSE  )&
                 &-RCORDIT(JLEVL)*ZSPX(JLEVL+(1+INUM_T)*NFLEVL,JN,1)
                PSPSP(JSE+1)=PSPSP(JSE+1)&
                 &-RCORDIT(JLEVL)*ZSPX(JLEVL+(1+INUM_T)*NFLEVL,JN,2)
              ENDDO
            ENDIF
            DO JLEV=1,NFLEVL
              PSPVOR(JLEV,JSE  )=ZSPX(JLEV         ,JN,1)*ZLAPIN
              PSPVOR(JLEV,JSE+1)=ZSPX(JLEV         ,JN,2)*ZLAPIN
              PSPDIV(JLEV,JSE  )=ZSPX(JLEV+  NFLEVL,JN,1)*ZLAPIN
              PSPDIV(JLEV,JSE+1)=ZSPX(JLEV+  NFLEVL,JN,2)*ZLAPIN
              PSPT  (JLEV,JSE  )=ZSPX(JLEV+(1+INUM_T)*NFLEVL,JN,1)
              PSPT  (JLEV,JSE+1)=ZSPX(JLEV+(1+INUM_T)*NFLEVL,JN,2)
              IF(LSPQ) THEN
                PSPQ(JLEV,JSE  )=ZSPX(JLEV+(1+INUM_Q)*NFLEVL,JN,1)
                PSPQ(JLEV,JSE+1)=ZSPX(JLEV+(1+INUM_Q)*NFLEVL,JN,2)
              ENDIF
              IF(LSPO3) THEN
                PSPO3(JLEV,JSE  )=ZSPX(JLEV+(1+INUM_O3)*NFLEVL,JN,1)
                PSPO3(JLEV,JSE+1)=ZSPX(JLEV+(1+INUM_O3)*NFLEVL,JN,2)
              ENDIF
            ENDDO
          ENDDO

        ENDDO

        IF (NPRTRV > 1) THEN

!               Surface Pressure temperature update has been delayed
!               in order to reduce communication. First we gather all 
!               diffused temperature levels on all PE's within an A-set

          CALL GATHERT(ZSPXTG)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN=IM,NSMAX
              JSE=NASM0(IM)+2*(JN-IM)
              ZLAPIN=RLAPIN(JN)
              DO JLEVG=1,NFLEVG
                PSPSP(JSE  )=PSPSP(JSE  )&
                 &-RCORDIT(JLEVG)*ZSPXTG(JLEVG,JN,1,JMLOC)
                PSPSP(JSE+1)=PSPSP(JSE+1)&
                 &-RCORDIT(JLEVG)*ZSPXTG(JLEVG,JN,2,JMLOC)
              ENDDO
            ENDDO
          ENDDO
          DEALLOCATE (ZSPXTG)
        ENDIF

      ENDIF

    ENDIF

  ENDIF

!     ------------------------------------------------------------------

!*       2.    SPECIAL ENHANCED HORIZONTAL DIFFUSION.
!              --------------------------------------

  IF (LFREIN) THEN
    CALL ABOR1('SPCDM : LFREIN not implemented for adjoint')

!         DO JLEV=1,NFLEVL
!           ILEVG=ILEV0+JLEV
!           DO JSP=KSTA,KEND
!             IN=NVALUE(JSP)
!             ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(IN)))*VMAX(JLEV)
!             ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
!             PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)*ZFACFR
!             PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)*ZFACFR
!             PSPT  (JLEV,JSP)=(PSPT (JLEV,JSP)+RCORDIT(ILEVG)*
!    &           PSPSP(JSP)*RFREIN*MAX(0.,ZCFL-FLCCRI))*ZFACFR
!             IF(LSPQ) THEN
!               PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)*ZFACFR
!             ENDIF
!             IF(LSPO3) THEN
!               PSPO3(JLEV,JSP)=PSPO3(JLEV,JSP)*ZFACFR
!             ENDIF
!           ENDDO
!         ENDDO

!         DO JVAR=1,NFPASS
!           DO JLEV=1,NFLEVL
!             DO JSP=KSTA,KEND
!               IN=NVALUE(JSP)
!               ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(IN)))*VMAX(JLEV)
!               ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
!               PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)*ZFACFR
!             ENDDO
!           ENDDO
!         ENDDO

  ENDIF

!     ------------------------------------------------------------------

!*      4.   SMOOTHING OF AUX FIELDS FOR LINEAR GRID CASE.
!              --------------------------------------------

  IF (CDCONF == 'F') THEN
    CALL ABOR1('SPCHORAD: ADJOINT OF LINEAR GRID FILTERING' //&
     &' NOT IMPLEMENTED')
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCHORAD
