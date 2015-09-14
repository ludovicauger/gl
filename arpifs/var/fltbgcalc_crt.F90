SUBROUTINE FLTBGCALC_CRT(YDGEOMETRY,PSP2VAR,PSP3VAR,PGP2M4,PGP3M4)
!-----------------------------------------------------------------------
!*** *FLTBGCALC_CRT* ***
!
!   Purpose.
!   --------
!      To calculate a spectral filter to the variances of 
!      background error.
!      Uses dichotomy to compute 'optimal' truncations.
! 
!   Interface.
!   ----------
! 
!      CALL FLTBGCALC_CRT(PSP2VAR,PSP3VAR,PGP2M4,PGP3M4)
! 
!   Explicit arguments : 
!   --------------------           
! 
!   Reference.
!   ----------
!   Ménétrier et. al. MWR 2015 Part I
!
!   Author.
!   -------
!      Benjamin Ménétrier and Yann Michel
! 
!   Modifications.
!   --------------
!      Original   2014-
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCST,   ONLY : RPI
USE YOMLAP,   ONLY : YRLAP
USE YOMLUN,   ONLY : NULOUT
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP0,   ONLY : MYPROC, NPROC
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE MPL_MODULE, ONLY: MPL_SEND,MPL_RECV,MPL_BARRIER
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(INOUT) :: PSP2VAR(:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSP3VAR(:,:,:)
REAL(KIND=JPRB),INTENT(IN)    :: PGP2M4(:,:,:)
REAL(KIND=JPRB),INTENT(IN)    :: PGP3M4(:,:,:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1,ITERS_DICHOTOMY=20
REAL(KIND=JPRB), EXTERNAL :: SPECDOTPROD
INTEGER(KIND=JPIM) :: ITER,INMEMBERS,ITAG,IPROC
INTEGER(KIND=JPIM) :: JFIELD, JLEV, INM, IM, JN,&
     & IPTJB, IGPBLKS, JMLOC, JIR
REAL(KIND=JPRB),ALLOCATABLE :: ZAVG(:),ZSPINIT(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTRUNC,ZTRUNCDELTA,ZCRIT,ZVARSQAVG,ZM4AVG
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FLTBGCALC_CRT',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
 & NUMP=>YDGEOMETRY%YRDIM%NUMP, NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NGPTOTG=>YDGEOMETRY%YRGEM%NGPTOTG)
!-----------------------------------------------------------------------
!* Simple alias
INMEMBERS=JB_STRUCT%WJBCONF%N_BGMEMBERS
IGPBLKS=(NGPTOT-1)/NPROMA+1

ITAG=4321                    ! use some random tag?
ALLOCATE(ZAVG(NPROC))
ALLOCATE(ZSPINIT(NSPEC2))

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
   IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
   ! 2D variables
   IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      !* Spatial filter
      ZSPINIT=PSP2VAR(IPTJB,:)
      ZTRUNC=0.5*REAL(JB_STRUCT%CONFIG%NSMAXT,JPRB)
      ZTRUNCDELTA=ZTRUNC
      !* Squared variance mean
      ZAVG=0.0
      ZAVG(MYPROC)=SPECDOTPROD(YDGEOMETRY,PSP2VAR(IPTJB,:),PSP2VAR(IPTJB,:))
      IF (NPROC > 1) THEN
         !* Send to IOMASTER
         IF(MYPROC/=IOMASTER)THEN
            CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
         ENDIF
         !* Receive in IOMASTER
         IF (MYPROC==IOMASTER) THEN
            DO IPROC=1,NPROC
               IF(IPROC/=IOMASTER) THEN
                  CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
               ENDIF
            ENDDO
         ENDIF
         CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
         ITAG=ITAG+1
      ENDIF
      IF(MYPROC==IOMASTER) THEN
         ZVARSQAVG=SUM(ZAVG)
      ENDIF
      !* Fourth-order moment mean
      ZAVG=0.0
      ZAVG(MYPROC) = SUM(PGP2M4(:,IPTJB,:))
      IF (NPROC > 1) THEN
         !* Send to IOMASTER
         IF(MYPROC/=IOMASTER)THEN
            CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
         ENDIF
         !* Receive in IOMASTER
         IF (MYPROC==IOMASTER) THEN
            DO IPROC=1,NPROC
               IF(IPROC/=IOMASTER) THEN
                  CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
               ENDIF
            ENDDO
         ENDIF
         CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
         ITAG=ITAG+1
      ENDIF
      IF(MYPROC==IOMASTER) THEN
         ZM4AVG=SUM(ZAVG)/REAL(NGPTOTG,JPRB)
      ENDIF
      ! Dichotomy Loop
      DO ITER=1,ITERS_DICHOTOMY
         !* Set to initial value
         PSP2VAR(IPTJB,:)=0.0_JPRB
         !* Filtering
         DO JMLOC=1,NUMP
            IM=YRLAP%MYMS(JMLOC)
            DO JIR=0,MIN(1,IM)
               DO JN=IM,NSMAX
                  INM =YRLAP%NASM0(IM)+(JN-IM)*2+JIR
                  IF (JN<(JB_STRUCT%CONFIG%NSMAXT+1)) THEN
                     PSP2VAR(IPTJB,INM)=ZSPINIT(INM)*&
                          &  (COS(0.5_JPRB*RPI*MIN(REAL(JN,JPRB),ZTRUNC)/ZTRUNC))**2
                  ELSE
                     PSP2VAR(IPTJB,INM)=0.0_JPRB
                  ENDIF
               ENDDO
            ENDDO
         ENDDO
         !* Criterion estimation
         ZAVG=0.0
         ZAVG(MYPROC)=SPECDOTPROD(YDGEOMETRY,PSP2VAR(IPTJB,:),ZSPINIT)
         IF (NPROC > 1) THEN
            !* Send to IOMASTER
            IF(MYPROC/=IOMASTER)THEN
               CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
            ENDIF
            !* Receive in IOMASTER
            IF (MYPROC==IOMASTER) THEN
               DO IPROC=1,NPROC
                  IF(IPROC/=IOMASTER) THEN
                     CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                  ENDIF
               ENDDO
            ENDIF
            CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
            ITAG=ITAG+1
         ENDIF
         IF(MYPROC==IOMASTER) THEN
            IF (JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
               ! Gaussian case
               ZCRIT=ZVARSQAVG - REAL(INMEMBERS+1,JPRB)/REAL(INMEMBERS-1,JPRB)*SUM(ZAVG)
            ELSE
               ! General case
               ZCRIT=ZVARSQAVG - REAL(INMEMBERS*(INMEMBERS-2)*(INMEMBERS-3),JPRB)/&
                    & REAL((INMEMBERS-1)*(INMEMBERS**2-3*INMEMBERS+3),JPRB)*SUM(ZAVG)&
                    & - REAL(INMEMBERS,JPRB)**2/REAL((INMEMBERS-1)*(INMEMBERS**2-3*INMEMBERS+3),JPRB)*ZM4AVG
            ENDIF
         ENDIF
         !* Test
         IF(MYPROC==IOMASTER) THEN
            ! WRITE(NULOUT,*) IPTJB,0,ITER,':',ZTRUNC,ZCRIT
            IF(ZCRIT<0.0) THEN
               ! Stronger filtering
               ZTRUNCDELTA=-0.5_JPRB*ABS(ZTRUNCDELTA)
            ELSE
               ! Lighter filtering
               ZTRUNCDELTA=0.5_JPRB*ABS(ZTRUNCDELTA)
            ENDIF
            ZTRUNC=ZTRUNC + ZTRUNCDELTA
         ENDIF
         IF (NPROC > 1) THEN
            !* Send value from IOMASTER
            IF (MYPROC==IOMASTER) THEN
               DO IPROC=1,NPROC
                  IF(IPROC/=IOMASTER) THEN
                     CALL MPL_SEND(ZTRUNC,KDEST=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                  ENDIF
               ENDDO
            ENDIF
            !* Receive from IOMASTER
            IF (MYPROC/=IOMASTER) THEN
               CALL MPL_RECV(ZTRUNC,KSOURCE=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
            ENDIF
            CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
            ITAG=ITAG+1
         ENDIF
      ENDDO ! ITER
      ! writes to listing so that you can build your own climatological truncation file
      IF(MYPROC==IOMASTER) THEN
         WRITE(NULOUT,*) JB_STRUCT%SPJB_VARS_INFO(JFIELD)%COR_STRING,' T=',NINT(ZTRUNC,JPIM)
      ENDIF
   ELSE
      ! 3D variables
      DO JLEV=1,NFLEVL
         !* Spatial filter
         ZSPINIT=PSP3VAR(JLEV,:,IPTJB)
         ZTRUNC=0.5*REAL(JB_STRUCT%CONFIG%NSMAXT,JPRB)
         ZTRUNCDELTA=ZTRUNC
         !* Squared variance mean
         ZAVG=0.0
         ZAVG(MYPROC)=SPECDOTPROD(YDGEOMETRY,PSP3VAR(JLEV,:,IPTJB),PSP3VAR(JLEV,:,IPTJB))
         IF (NPROC > 1) THEN
            !* Send to IOMASTER
            IF(MYPROC/=IOMASTER)THEN
               CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
            ENDIF
            !* Receive in IOMASTER
            IF (MYPROC==IOMASTER) THEN
               DO IPROC=1,NPROC
                  IF(IPROC/=IOMASTER) THEN
                     CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                  ENDIF
               ENDDO
            ENDIF
            CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
            ITAG=ITAG+1
         ENDIF
         IF(MYPROC==IOMASTER) THEN
            ZVARSQAVG=SUM(ZAVG)
         ENDIF
         !* Fourth-order moment mean
         ZAVG=0.0
         ZAVG(MYPROC) = SUM(PGP3M4(:,JLEV,IPTJB,:))
         IF (NPROC > 1) THEN
            !* Send to IOMASTER
            IF(MYPROC/=IOMASTER)THEN
               CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
            ENDIF
            !* Receive in IOMASTER
            IF (MYPROC==IOMASTER) THEN
               DO IPROC=1,NPROC
                  IF(IPROC/=IOMASTER) THEN
                     CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                  ENDIF
               ENDDO
            ENDIF
            CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
            ITAG=ITAG+1
         ENDIF
         IF(MYPROC==IOMASTER) THEN
            ZM4AVG=SUM(ZAVG)/REAL(NGPTOTG,JPRB)
         ENDIF
         ! Dichotomy Loop
         DO ITER=1,ITERS_DICHOTOMY
            !* Set to initial value
            PSP3VAR(JLEV,:,IPTJB)=0.0_JPRB
            !* Filtering
            DO JMLOC=1,NUMP
               IM=YRLAP%MYMS(JMLOC)
               DO JIR=0,MIN(1,IM)
                  DO JN=IM,NSMAX
                     INM =YRLAP%NASM0(IM)+(JN-IM)*2+JIR  
                     IF (JN<(JB_STRUCT%CONFIG%NSMAXT+1)) THEN
                        PSP3VAR(JLEV,INM,IPTJB)=ZSPINIT(INM)*&
                             & (COS(0.5_JPRB*RPI*MIN(REAL(JN,JPRB),ZTRUNC)/ZTRUNC))**2
                     ELSE
                        PSP3VAR(JLEV,INM,IPTJB)=0.0_JPRB
                     ENDIF
                  ENDDO
               ENDDO
            ENDDO
            !* Criterion estimation
            ZAVG=0.0
            ZAVG(MYPROC)=SPECDOTPROD(YDGEOMETRY,PSP3VAR(JLEV,:,IPTJB),ZSPINIT)
            IF (NPROC > 1) THEN
               !* Send to IOMASTER
               IF(MYPROC/=IOMASTER)THEN
                  CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
               ENDIF
               !* Receive in IOMASTER
               IF (MYPROC==IOMASTER) THEN
                  DO IPROC=1,NPROC
                     IF(IPROC/=IOMASTER) THEN
                        CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                     ENDIF
                  ENDDO
               ENDIF
               CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
               ITAG=ITAG+1
            ENDIF
            IF(MYPROC==IOMASTER) THEN
               IF(JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
                  ! Gaussian case
                  ZCRIT=ZVARSQAVG - REAL(INMEMBERS+1,JPRB)/REAL(INMEMBERS-1,JPRB)*SUM(ZAVG)
               ELSE
                  ! General case
                  ZCRIT=ZVARSQAVG - REAL(INMEMBERS*(INMEMBERS-2)*(INMEMBERS-3),JPRB)/&
                       & REAL((INMEMBERS-1)*(INMEMBERS**2-3*INMEMBERS+3),JPRB)*SUM(ZAVG)&
                       & - REAL(INMEMBERS,JPRB)**2/REAL((INMEMBERS-1)*(INMEMBERS**2-3*INMEMBERS+3),JPRB)*ZM4AVG
               ENDIF
            ENDIF
            !* Test
            IF(MYPROC==IOMASTER) THEN
               ! WRITE(NULOUT,*) IPTJB,JLEV,ITER,':',ZTRUNC,ZCRIT
               IF(ZCRIT<0.0) THEN
                  ! Stronger filtering
                  ZTRUNCDELTA=-0.5_JPRB*ABS(ZTRUNCDELTA)
               ELSE
                  ! Lighter filtering
                  ZTRUNCDELTA=0.5_JPRB*ABS(ZTRUNCDELTA)
               ENDIF
               ZTRUNC=ZTRUNC + ZTRUNCDELTA
            ENDIF
            IF (NPROC > 1) THEN
               !* Send value from IOMASTER
               IF (MYPROC==IOMASTER) THEN
                  DO IPROC=1,NPROC
                     IF(IPROC/=IOMASTER) THEN
                        CALL MPL_SEND(ZTRUNC,KDEST=IPROC,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
                     ENDIF
                  ENDDO
               ENDIF
               !* Receive from IOMASTER
               IF (MYPROC/=IOMASTER) THEN
                  CALL MPL_RECV(ZTRUNC,KSOURCE=IOMASTER,KTAG=ITAG,CDSTRING='FLTBGCALC_CRT:')
               ENDIF
               CALL MPL_BARRIER(CDSTRING='FLTBGCALC_CRT:')
               ITAG=ITAG+1
            ENDIF
         ENDDO ! ITER
         ! writes to listing so that you can build your own climatological truncation file
         IF(MYPROC==IOMASTER) THEN
            WRITE(NULOUT,*) JB_STRUCT%SPJB_VARS_INFO(JFIELD)%COR_STRING,JLEV,' T=',NINT(ZTRUNC,JPIM)
         ENDIF
      ENDDO
   ENDIF
ENDDO
!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FLTBGCALC_CRT',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
END SUBROUTINE FLTBGCALC_CRT
 !-----------------------------------------------------------------------
REAL(KIND=JPRB) FUNCTION SPECDOTPROD(YDDIM,PSP1,PSP2)
!     SPECDOTPROD - Dot product in spectral space
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE YOMDIM , ONLY : TDIM
USE PARKIND1,ONLY : JPIM,JPRB
USE YOMLAP,ONLY : YRLAP
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 !-----------------------------------------------------------------------
IMPLICIT NONE
 !-----------------------------------------------------------------------
TYPE(TDIM) , INTENT(INOUT) :: YDDIM
REAL(KIND=JPRB),INTENT(IN) :: PSP1(YDDIM%NSPEC2)
REAL(KIND=JPRB),INTENT(IN) :: PSP2(YDDIM%NSPEC2)
INTEGER(KIND=JPIM) :: JMLOC,IM,JIR,JN,INM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 !-----------------------------------------------------------------------
!* Initialization
IF (LHOOK) CALL DR_HOOK('FLTBGCALC_CRT:SPECDOTPROD',0,ZHOOK_HANDLE)
SPECDOTPROD = 0.0_JPRB
!* Accumulation
DO JMLOC=1,YDDIM%NUMP
   IM=YRLAP%MYMS(JMLOC)
   DO JIR=0,MIN(1,IM)
      DO JN=IM,YDDIM%NSMAX
         INM =YRLAP%NASM0(IM)+(JN-IM)*2+JIR
         IF(IM==0) THEN
            SPECDOTPROD = SPECDOTPROD + PSP1(INM)*PSP2(INM)
         ELSE
            SPECDOTPROD = SPECDOTPROD + 2.0*PSP1(INM)*PSP2(INM)
         ENDIF
      ENDDO
   ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('FLTBGCALC_CRT:SPECDOTPROD',1,ZHOOK_HANDLE)

END FUNCTION SPECDOTPROD
!-----------------------------------------------------------------------

