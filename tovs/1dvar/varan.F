      SUBROUTINE VARAN(LPRINT,PAVB,PSAVB,PSSVB,PCV,PEMIS,
     *                 PPRES,TBM,NDVCH,KDVCH,IRETYP,ISERIES,
     *                 ISATID,ISUBTYPE,KSFTYP,XLAT,XLON,PAVN,
     *                 PSAVN,PSSVN,ICNV,IFAIL,COSTB,COSTM)

! ROUTINE.
! --------
!     VARAN  

! PURPOSE.
! --------
!     ROUTINE CALLED WITHIN ADVAR TO ITERATIVELY ADJUST 
!     BACKGROUND PROFILE 

! INTERFACE.
! ----------
!    CALL VARAN(LPRINT,PAVB,PSAVB,PSSVB,PCV,PEMIS,PPRES,TBM,NDVCH,
!   *           KDVCH,IRETYP,ISERIES,ISATID,ISUBTYPE,KSFTYP,XLAT,
!   *           XLON,PAVN,PSAVN,PSSVN,ICNV,IFAIL,COSTB,COSTM)

! INPUT.
! ------
!   LPRINT   - diagnostic printing option
!   PAVB     - background air variable profiles
!   PSAVB    - background surface air variables
!   PSSVB    - background surface skin variables
!   PCV      - background cloud variables; fixed
!   PEMIS    - background emissivities; fixed
!   PPRES    - pressure levels for RT calculations
!   TBM      - measured brightness temperatures
!   NDVCH    - number of adjusting channels
!   KDVCH    - indices of adjusting channels
!   IRETYP   - cloud clearing path
!   ISERIES  - satellite series index from available list
!   ISATID   - satellite id index from available list
!   ISUBTYPE - satellite subtype index from available list
!   KSFTYP   - surface indicator
!   XLAT     - observation lat
!   XLON     - observation lon

! OUTPUT.
! -------
!   PAVN   - adjusted air variable profiles
!   PSAVN  - adjusted surface air variables
!   PSSVN  - adjusted surface skin variables
!   IFAIL  - failure flag
!   ICNV   - number of iterations required for convergence
!   COSTB  - background cost values                     
!   COSTM  - measurement cost values

! EXTERNALS.
! ----------
!       CALINC - calculates profile adjustment from TB increment
!       SETC   - set background errors
!       SETE   - set observation errors

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series, id's and subtypes
! Unnecessary diagnostics output removal on FUJITSU (26/11/97, Sami Saarinen)

      USE YOMLUN, ONLY : NULOUT

#include "param_1dvar.h"

      INTEGER, PARAMETER :: NL=JPRTLEV

!  Dummy Variables

      LOGICAL, INTENT(IN)  :: LPRINT

      INTEGER, INTENT(IN)  :: NDVCH
      INTEGER, INTENT(IN)  :: KDVCH(NDVCH)
      INTEGER, INTENT(IN)  :: IRETYP, KSFTYP
      INTEGER, INTENT(IN)  :: ISERIES, ISATID, ISUBTYPE

      REAL,    INTENT(IN)  :: PAVB(JPRTLEV,JPRTAV)
      REAL,    INTENT(IN)  :: PSAVB(JPRTSAV)
      REAL,    INTENT(IN)  :: PSSVB(JPRTSSV)
      REAL,    INTENT(IN)  :: PCV(JPRTCV)
      REAL,    INTENT(IN)  :: PPRES(JPRTLEV)
      REAL,    INTENT(IN)  :: PEMIS(NDVCH)
      REAL,    INTENT(IN)  :: TBM(NDVCH)
      REAL,    INTENT(IN)  :: XLAT, XLON

      REAL,    INTENT(OUT) :: PAVN(JPRTLEV,JPRTAV)
      REAL,    INTENT(OUT) :: PSAVN(JPRTSAV)
      REAL,    INTENT(OUT) :: PSSVN(JPRTSSV)
      INTEGER, INTENT(OUT) :: IFAIL, ICNV
      REAL,    INTENT(OUT) :: COSTB(JPTLNPF), COSTM(NDVCH)

!  Common Blocks

#include "comauxrt.h"
#include "comauxdv.h"
#include "plotdat.h"

!  Local Variables

      REAL    :: CNVLIM(JPTLNPF) = 0.4
      REAL    :: CSTFAC(0:1) = (/1.5,1.0/)
      INTEGER :: ITMAX = 5

      REAL :: GAVN(JPRTLEV,JPRTAV,NDVCH)
      REAL :: GSAVN(JPRTSAV,NDVCH)
      REAL :: GSSVN(JPRTSSV,NDVCH)
      REAL :: GCV(JPRTCV,NDVCH)
      REAL :: GEMIS(NDVCH,NDVCH)

      REAL :: PROFB(JPTLNPF)
      REAL :: PROFN(JPTLNPF)
      REAL :: PROFB_LNQ(JPTLNPF)
      REAL :: PROFN_LNQ(JPTLNPF)
      REAL :: DPROF(JPTLNPF)
      REAL :: C(JPTLNPF,JPTLNPF), CREL(JPTLNPF,JPTLNPF)
      REAL :: XKTN(JPTLNPF,NDVCH)
      REAL :: DTB(NDVCH), TBN(NDVCH), TBSDEV(NDVCH)
      REAL :: BCOR(NDVCH)
      REAL :: ETB(NDVCH,NDVCH)

      LOGICAL :: CONV, FIRSTP, FIRSTT
      INTEGER :: I, IFAILTB, IFAILPRF, IT, ILAST, J
      REAL    :: SATLIM

! Start of Routine
! ----------------

! Set up forecast error covariance matrices for this profile      
! ----------------------------------------------------------

      CALL SETC(XLAT,XLON,PSSVB,KSFTYP,C,CREL)

      IF (LPRINT) THEN

        WRITE(NULOUT,*) 'SETC COMPLETED:'
        WRITE(NULOUT,*) 'BACKGROUND ERROR STD DEV:'
        WRITE(NULOUT,20) (SQRT(CREL(I,I)),I=1,JPTLNPF)
 20     FORMAT(1X,10F7.2)

!  Temperature

        DO I=1, NL
          DO J=1, NL
            CORT(I,J) = CREL(I,J)/SQRT(CREL(I,I)*CREL(J,J))
          ENDDO
        ENDDO
        WRITE(NULOUT,*) 'BACKGROUND TEMPERATURE ERROR CORRELATIONS'
        DO I=2, NL, 2
          WRITE(NULOUT,30) PPRES(I), NINT(CORT(I,2:NL:2)*100.0)
        ENDDO
 30     FORMAT(1X,F5.0,22I4)

!  Water vapour

        DO I=NL+1, 2*NL
          DO J=NL+1, 2*NL
            CORQ(I-NL,J-NL) = CREL(I,J)/SQRT(CREL(I,I)*CREL(J,J))
          ENDDO
        ENDDO
        WRITE(NULOUT,*) 'BACKGROUND HUMIDITY ERROR CORRELATIONS'
        DO I=1, NL
          WRITE(NULOUT,30)
     *    PPRES(I),NINT(CORQ(I,2:NL:2)*100.0)
        ENDDO

      ENDIF
                                                             
! Set up TB error covariance
! --------------------------

      CALL SETE(ISERIES,ISATID,ISUBTYPE,PSSVB,KSFTYP,IRETYP,
     *     NDVCH,KDVCH,TBSDEV,ETB)
                                 
      IF (LPRINT) THEN
        WRITE(NULOUT,*) 'SETE COMPLETED:'
        WRITE(NULOUT,*) 'SQRT TB ERROR VARIANCES :'
        WRITE(NULOUT,20) (SQRT(ETB(I,I)),I=1,NDVCH)
      ENDIF
                                                         
! Initialise adjustment of profile
! --------------------------------

      ICNV = 999

!  Build profile vector for minimisation

      PROFB(1:JPRTLEV)             = PAVB(1:JPRTLEV,1)
      PROFB(1+JPRTLEV:2*JPRTLEV)   = PAVB(1:JPRTLEV,2)
      PROFB(1+2*JPRTLEV:3*JPRTLEV) = PAVB(1:JPRTLEV,3)

      PROFB(IOFS+1) = PSAVB(1)
      PROFB(IOFS+2) = PSAVB(2)
      PROFB(IOFS+3) = PSSVB(1)
      PROFB(IOFS+4) = PSAVB(3)
      PROFB(IOFS+5) = YOZONE     ! Total column ozone 
      PROFB(IOFS+6) = PCV(1)     ! Cloud parameters
      PROFB(IOFS+7) = PCV(2)

      PROFB(IOFS+8) = YEMIS      ! Microwave emissivity
      PROFB(IOFS+9) = IEMIS      ! Infrared emissivity
      PROFB(IOFS+10:IOFS+12) = 0.0

!  Convert background q from kg/kg to ln(g/kg)

      PROFB_LNQ = PROFB  
      PROFB_LNQ(JPRTLEV+1:2*JPRTLEV) = 
     *  LOG(1000.0*PROFB(JPRTLEV+1:2*JPRTLEV))
      PROFB_LNQ(IOFS + 2) =  LOG(1000.0*PROFB(IOFS + 2))

! Initialise iterations with forecast profile

      PAVN  = PAVB
      PSAVN = PSAVB
      PSSVN = PSSVB

      PROFN     = PROFB     
      PROFN_LNQ = PROFB_LNQ      

      DPROF = 0.0
      COSTB = 0.0
      DTB(1:NDVCH)   = 0.0
      COSTM(1:NDVCH) = 0.0

      FIRSTP = .TRUE.
      FIRSTT = .TRUE.

      IFAILTB  = 0   
      IFAILPRF = 0   

! Begin iterative adjustment of profile                   
! -------------------------------------

      DO IT=1, ITMAX  

        IF (LPRINT) WRITE(NULOUT,*) '*** ITERATION ***', IT  

!  Perform radiative transfer (and gradient) calculations         

        CALL RTMOD(PAVN,PSAVN,PSSVN,PCV,PEMIS,PPRES,NDVCH,
     *       KDVCH,ISERIES,ISATID,ISUBTYPE,TBN,BCOR,IFAIL,IFAILPRF) 
        IF (IFAIL == 999.OR.IFAILPRF == 888) RETURN 
        IF (LPRINT) THEN
          WRITE(NULOUT,*) 'RTMOD COMPLETE:'
          WRITE(NULOUT,*) 'TBN='
          WRITE(NULOUT,40) TBN(1:NDVCH)
        ENDIF
 40     FORMAT(1X,10F8.2)

        CALL RTMODK(GAVN,GSAVN,GSSVN,GCV,GEMIS,PPRES,NDVCH,
     *       KDVCH,ISERIES,ISATID,ISUBTYPE,PAVN,PSAVN,
     *       PSSVN,PCV,PEMIS,IFAIL,IFAILPRF)
        IF (IFAIL == 999.OR.IFAILPRF == 888) RETURN 

!  Build gradient vector with respect to single profile vector

        DO I=1,NDVCH

          XKTN(1:JPRTLEV,I)             = GAVN(1:JPRTLEV,1,I)
          XKTN(1+JPRTLEV:2*JPRTLEV,I)   = GAVN(1:JPRTLEV,2,I)
          XKTN(1+2*JPRTLEV:3*JPRTLEV,I) = 0.0    ! Zero ozone gradient for now

          XKTN(IOFS+1,I) = GSAVN(1,I)
          XKTN(IOFS+2,I) = GSAVN(2,I)
          XKTN(IOFS+3,I) = GSSVN(1,I)
          XKTN(IOFS+4,I) = GSAVN(3,I)

          XKTN(IOFS+5:IOFS+12,I) = 0.0           ! Zero gradient for fixed parameters

        END DO
        
!  Convert gradient to be with respect to ln(g/kg) - profile and q 2m

        DO I=1,NDVCH
          XKTN(JPRTLEV+1:2*JPRTLEV,I) = XKTN(JPRTLEV+1:2*JPRTLEV,I)
     *         * PROFN(JPRTLEV+1:2*JPRTLEV)
          XKTN(IOFS + 2,I) = XKTN(IOFS + 2,I) * PROFN(IOFS + 2)
        END DO

!  Calculate TB and corresponding profile increments

        CALL CHKTB(ISERIES,ISUBTYPE,NDVCH,KDVCH,TBM,TBN,PSSVB,
     *             KSFTYP,XLAT,IFAIL)
        IF (IFAIL /= 0) THEN
          WRITE(NULOUT,*) 'CHKTB FAIL IN VARAN AT ', 
     *    XLAT, XLON, ISERIES,ISATID,ISUBTYPE, KSFTYP, IFAIL
          RETURN
        ENDIF

        DTB(1:NDVCH) = TBM(1:NDVCH) - TBN(1:NDVCH)                              
        IF (LPRINT) THEN
          PKTN(:) = XKTN(:,1)
          WRITE(NULOUT,*) 'INPUT TB SIGNAL TBM-TBN' 
          WRITE(NULOUT,50) KDVCH(1:NDVCH)  
          WRITE(NULOUT,20) DTB(1:NDVCH) 
        ENDIF 
 50     FORMAT(1X,10I7)

        CALL CALINC(C,CREL,XKTN,ETB,KDVCH,NDVCH,JPTLNPF,DTB,
     *              PROFB_LNQ,PROFN_LNQ,DPROF,IFAILTB)        
        IF ((IFAILTB /= 0) .AND. (FIRSTT)) THEN
          WRITE(NULOUT,*) 'CHKTB FAIL IN CALINC AT ', 
     *    XLAT, XLON, ISERIES,ISATID,ISUBTYPE, KSFTYP, IFAILTB
          FIRSTT = .FALSE.
        ENDIF

!  Ignore channels not used in 4DVAR over land, NB update when 4DVAR changes.

        IF ((KSFTYP == 0) .AND. 
     *      ( ((IFAILTB >= 507) .AND. (IFAILTB <= 510)) .OR.
     *        ((IFAILTB >= 513) .AND. (IFAILTB <= 522)) ) )
     *    IFAILTB = 0

        IF (LPRINT) THEN            
          WRITE(NULOUT,*) 
     *    'CALCULATED  PROFILE ADJUSTMENTS (HUMIDITY IN LN(G/KG)):' 
          WRITE(NULOUT,20) DPROF
        ENDIF

!  Check for convergence and apply increment to profile     

        CONV = .TRUE.                                                 
        DO I=1, JPTLNPF-8                                         
          IF (ABS(DPROF(I)) > CNVLIM(I)*SQRT(C(I,I))) THEN        
            CONV = .FALSE.                                             
            ILAST = I                                                 
          ENDIF                                                  
        ENDDO   

        PROFN_LNQ = PROFN_LNQ + DPROF

!  Construct profile with q in kg/kg

        PROFN = PROFN_LNQ
        PROFN(JPRTLEV+1:2*JPRTLEV) = 
     *    EXP(PROFN_LNQ(JPRTLEV+1:2*JPRTLEV)) * 1.0E-03
        PROFN(IOFS + 2) = EXP(PROFN_LNQ(IOFS + 2)) * 1.0E-03
  
!  Construct new interface variables from adjusted profile

        PAVN(1:JPRTLEV,1) = PROFN(1:JPRTLEV)
        PAVN(1:JPRTLEV,2) = PROFN(1+JPRTLEV:2*JPRTLEV) 
        PAVN(1:JPRTLEV,3) = PROFN(1+2*JPRTLEV:3*JPRTLEV)

        PSAVN(1) = PROFN(IOFS+1)
        PSAVN(2) = PROFN(IOFS+2)
        PSSVN(1) = PROFN(IOFS+3)
        PSAVN(3) = PROFN(IOFS+4)

!  Check profile has not violated physical limits

        SATLIM = 2.0   
        CALL CHKPRF(ISERIES,ISATID,ISUBTYPE,PAVN,
     *              PSAVN,PPRES,SATLIM,IFAILPRF) 
        IF ((FIRSTP) .AND. (IFAILPRF /=0)) THEN 
          FIRSTP = .FALSE.                 
          WRITE(NULOUT,*) 'CHKPRF FAIL IN VARAN AT ',
     *    XLAT, XLON, ISERIES,ISATID,ISUBTYPE, KSFTYP, IFAILPRF
        ENDIF
        IF (IFAILPRF == 888) THEN
          IFAIL = 888
          RETURN
        ENDIF

        IF (CONV) THEN 

          IF (LPRINT) THEN
            WRITE(NULOUT,*)'CONVERGED- ADDING INCREMENTS AND RETURNING' 
          ENDIF

          ICNV = IT                                       

          DO I=1,JPTLNPF-8                                      
            COSTB(I) = (PROFN_LNQ(I)-PROFB_LNQ(I))/SQRT(C(I,I)) 
          ENDDO

          DTB(1:NDVCH) = TBM(1:NDVCH) - TBN(1:NDVCH)  

          DO I=1, NDVCH
            COSTM(I) = DTB(I)/SQRT(ETB(I,I))
            IF (ABS(COSTM(I)) > 
     *      CSTFAC(KSFTYP)*CSTLIM(ISERIES,ISUBTYPE,KDVCH(I))) THEN
              IFAIL = KDVCH(I)
            ENDIF
          ENDDO   

          IFAIL = MAX(IFAIL,IFAILPRF)
          IFAIL = MAX(IFAIL,IFAILTB)
          RETURN

        ELSE

          IF (LPRINT) THEN
            WRITE(NULOUT,*) 
     *      'NOT CONVERGED - ADDING INCREMENTS AND ITERATING AGAIN' 
          ENDIF

          IF (IT == ITMAX) THEN
            IF (LPRINT) THEN
              WRITE(NULOUT,*) 
     *         'RETURNING- MAXIMUM NUMBER OF ITERATIONS REACHED:',IT
            ENDIF

            ICNV = 999

            DTB(1:NDVCH) = TBM(1:NDVCH) - TBN(1:NDVCH)  

            DO I=1, NDVCH
              COSTM(I) = DTB(I)/SQRT(ETB(I,I))
              IFAIL = 99
            ENDDO

            IFAIL = MAX(IFAIL,IFAILPRF)
            IFAIL = MAX(IFAIL,IFAILTB)
            RETURN
          ENDIF

        ENDIF

      ENDDO 

! End of iterative loop
! ---------------------

! End of Routine
! --------------

      RETURN
      END SUBROUTINE VARAN
