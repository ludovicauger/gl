      SUBROUTINE VARAN(LPRINT,RTOVS,PROFB,TBM,NDVCH,KDVCH,IRETYP,PPSSAT,
     *                 ISERIES,ISATID,ISUBTYPE,KSFTYP,XLAT,XLON,PROFN,
     *                 ICNV,IFAIL,COSTB,COSTM)

! ROUTINE.
! --------
!     VARAN  

! PURPOSE.
! --------
!     ROUTINE CALLED WITHIN ADVAR TO ITERATIVELY ADJUST 
!     BACKGROUND PROFILE 

! INTERFACE.
! ----------
!    CALL VARAN(LPRINT,RTOVS,PROFB,TBM,NDVCH,KDVCH,IRETYP,PPSSAT,
!    ISERIES,ISATID,ISUBTYPE,KSFTYP,XLAT,XLON,PROFN,
!    ICNV,IFAIL,COSTB,COSTM)

! INPUT.
! ------
!   LPRINT   - diagnostic printing option
!   PROFB    - background profile
!   TBM      - measured brightness temperatures
!   NDVCH    - number of adjusting channels
!   KDVCH    - indices of adjusting channels
!   IRETYP   - cloud clearing path
!   PPSSAT   - surface pressure (Pa)
!   ISERIES  - satellite series index from available list
!   ISATID   - satellite id index from available list
!   ISUBTYPE - satellite subtype index from available list
!   KSFTYP   - surface indicator
!   XLAT     - observation lat
!   XLON     - observation lon
!   RTOVS    - FLAG FOR RTOVS (TRUE)

! OUTPUT.
! -------
!   PROFN  - adjusted profile after n iterations   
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

      LOGICAL, INTENT(IN)  :: LPRINT, RTOVS
      REAL,    INTENT(IN)  :: PROFB(JPTLNPF)
      INTEGER, INTENT(IN)  :: NDVCH
      REAL,    INTENT(IN)  :: TBM(NDVCH)
      INTEGER, INTENT(IN)  :: KDVCH(NDVCH)
      INTEGER, INTENT(IN)  :: IRETYP, ISERIES, ISATID, ISUBTYPE, KSFTYP
      REAL,    INTENT(IN)  :: PPSSAT, XLAT, XLON

      REAL,    INTENT(OUT) :: PROFN(JPTLNPF)
      INTEGER, INTENT(OUT) :: IFAIL, ICNV
      REAL,    INTENT(OUT) :: COSTB(JPTLNPF), COSTM(NDVCH)

!  Common Blocks

#include "comauxrt.h"
#include "comauxdv.h"
#include "cplevs.h"
#include "plotdat.h"

!  Local Variables

      REAL    :: CNVLIM(JPTLNPF) = 0.4
      REAL    :: CSTFAC(0:1) = (/1.5,1.0/)
      INTEGER :: ITMAX = 5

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

      CALL SETC(XLAT,XLON,PROFB,KSFTYP,C,CREL)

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
          WRITE(NULOUT,30) PLEVS(I), NINT(CORT(I,2:NL:2)*100.0)
        ENDDO
 30     FORMAT(1X,F5.0,20I3)

!  Water vapour

        DO I=NL+1, NL+JPHUMLV
          DO J=NL+1, NL+JPHUMLV
            CORQ(I-NL,J-NL) = CREL(I,J)/SQRT(CREL(I,I)*CREL(J,J))
          ENDDO
        ENDDO
        WRITE(NULOUT,*) 'BACKGROUND HUMIDITY ERROR CORRELATIONS'
        DO I=1, JPHUMLV
          WRITE(NULOUT,30)
     *    PLEVS(I+NL-JPHUMLV),NINT(CORQ(I,1:JPHUMLV)*100.0)
        ENDDO

      ENDIF
                                                             
! Set up TB error covariance
! --------------------------

      CALL SETE(ISERIES,ISATID,ISUBTYPE,PROFB,KSFTYP,IRETYP,
     *NDVCH,KDVCH,TBSDEV,ETB)
                                 
      IF (LPRINT) THEN
        WRITE(NULOUT,*) 'SETE COMPLETED:'
        WRITE(NULOUT,*) 'SQRT TB ERROR VARIANCES :'
        WRITE(NULOUT,20) (SQRT(ETB(I,I)),I=1,NDVCH)
      ENDIF
                                                         
! Initialise adjustment of profile
! --------------------------------

      ICNV = 999

      PROFN = PROFB      ! Initialise iterations with forecast profile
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

!  Check profile has not violated physical limits

        SATLIM = 2.0   
        CALL CHKPRF(PROFN,PPSSAT,SATLIM,IFAILPRF) 
        IF ((FIRSTP) .AND. (IFAILPRF /=0)) THEN 
          FIRSTP = .FALSE.                 
          WRITE(NULOUT,*) 'CHKPRF FAIL IN VARAN AT ',
     *    XLAT, XLON, ISERIES,ISATID,ISUBTYPE, KSFTYP, IFAILPRF
        ENDIF
        IF (IFAILPRF == 888) THEN
          IFAIL = 888
          RETURN
        ENDIF

!  Perform radiative transfer (and gradient) calculations         

        CALL RTMOD(PROFN,NDVCH,KDVCH,ISERIES,ISATID,
     *  ISUBTYPE,TBN,BCOR,IFAIL) 
        IF (IFAIL == 999) RETURN 
        IF (LPRINT) THEN
          WRITE(NULOUT,*) 'RTMOD COMPLETE:'
          WRITE(NULOUT,*) 'TBN='
          WRITE(NULOUT,40) TBN(1:NDVCH)
        ENDIF
 40     FORMAT(1X,10F8.2)

        CALL RTMODK(PROFN,NDVCH,KDVCH,ISERIES,ISATID,
     *  ISUBTYPE,XKTN,IFAIL)
        IF (IFAIL == 999) RETURN 

!  Calculate TB and corresponding profile increments

        CALL CHKTB(RTOVS,ISERIES,NDVCH,KDVCH,TBM,TBN,PROFB,KSFTYP,
     *   XLAT,IFAIL)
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

        CALL CALINC(C,CREL,XKTN,ETB,KDVCH,NDVCH,JPTLNPF,DTB,PROFB,           
     *              PROFN,DPROF,IFAILTB)        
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
          WRITE(NULOUT,*) 'CALCULATED  PROFILE ADJUSTMENTS:' 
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

        IF (CONV) THEN 

          IF (LPRINT) THEN
            WRITE(NULOUT,*)'CONVERGED- ADDING INCREMENTS AND RETURNING' 
          ENDIF

          ICNV = IT                                       

          PROFN = PROFN + DPROF

          DO I=1,JPTLNPF-8                                      
            COSTB(I) = (PROFN(I)-PROFB(I))/SQRT(C(I,I))                      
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

          PROFN = PROFN + DPROF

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
