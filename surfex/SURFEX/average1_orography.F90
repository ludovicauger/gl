!     #########
      SUBROUTINE AVERAGE1_OROGRAPHY(KLUOUT,KNBLINES,PLAT,PLON,PVALUE,OSHAD,PNODATA)
!     #######################################################
!
!!**** *AVERAGE1_OROGRAPHY* computes the sum of orography, squared orography
!!                              and subgrid orography characteristics
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    12/09/95
!!    C. Wastl    09/2014    Modifications for orographic shadowing
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_PGDWORK,       ONLY : XSUMVAL, XSUMVAL2, NSIZE, XSSQO, LSSQO, NSSO, &
                               NSIZE2, NSIZE3, NSIZE4, XSUMVAL4, XSUMVAL5, & !orographic shadowing
                               FILEN_SHA, SLO_WORK, ZSLO_WORK, SLONODAT, &
                               MAXRSH, MINRSH
USE MODD_SURF_ATM_SSO_n, ONLY : XMIN_ZS, XMAX_ZS, &
                                NFRAC_SHA    !orographic shadowing
!
USE MODI_GET_MESH_INDEX
USE MODD_POINT_OVERLAY, ONLY : NOVMX
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,                 INTENT(IN)    :: KLUOUT
INTEGER,                 INTENT(IN)    :: KNBLINES
REAL, DIMENSION(:),      INTENT(IN)    :: PLAT    ! latitude of the point to add
REAL, DIMENSION(:),      INTENT(IN)    :: PLON    ! longitude of the point to add
REAL, DIMENSION(:),      INTENT(IN)    :: PVALUE  ! value of the point to add
LOGICAL,                 INTENT(IN)    :: OSHAD   ! switch for orographic shadowing
REAL, OPTIONAL,          INTENT(IN)    :: PNODATA
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
INTEGER, DIMENSION(NOVMX,SIZE(PLAT)) :: IINDEX ! mesh index of all input points
                                         ! 0 indicates the point is out of the domain
INTEGER, DIMENSION(NOVMX,SIZE(PLAT)) :: ISSOX  ! X submesh index in their mesh of all input points
INTEGER, DIMENSION(NOVMX,SIZE(PLAT)) :: ISSOY  ! Y submesh index in their mesh of all input points
!
INTEGER :: JLOOP, JOVER        ! loop index on input arrays
REAL, DIMENSION(SIZE(PLAT)) :: ZVALUE
REAL :: ZNODATA
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!orographic shadowing
INTEGER :: SECT         ! loop index on ascept sections for orographic shadowing
INTEGER :: ISLOPE       ! loop index for field size of slope
REAL    :: FRACMIN, FRACMAX  ! boundaries of aspect sections for orographic shadowing
!----------------------------------------------------------------------------
!
!
!*    1.     Get position
!            ------------
!     
IF (LHOOK) CALL DR_HOOK('AVERAGE1_OROGRAPHY',0,ZHOOK_HANDLE)
!      
IF (PRESENT(PNODATA)) THEN
  ZVALUE(:) = PVALUE(:)
  ZNODATA = PNODATA
  CALL GET_MESH_INDEX(KLUOUT,KNBLINES,PLAT,PLON,IINDEX,ZVALUE,ZNODATA,NSSO,ISSOX,ISSOY)
ELSE
  ZVALUE(:) = 1.
  ZNODATA = 0.
  CALL GET_MESH_INDEX(KLUOUT,KNBLINES,PLAT,PLON,IINDEX,KSSO=NSSO,KISSOX=ISSOX,KISSOY=ISSOY)
ENDIF
!
!*    2.     Loop on all input data points
!            -----------------------------
!    
bloop: &
DO JLOOP = 1 , SIZE(PLAT)
!
  DO JOVER = 1, NOVMX
!
!*    3.     Tests on position
!            -----------------
!     
    IF (IINDEX(JOVER,JLOOP)==0) CYCLE bloop
    IF (OSHAD==.FALSE.)THEN
!
!*    4.     Summation
!            ---------
!
    NSIZE(IINDEX(JOVER,JLOOP))=NSIZE(IINDEX(JOVER,JLOOP))+1
!
!*    5.     Orography
!            ---------
!
    XSUMVAL(IINDEX(JOVER,JLOOP))=XSUMVAL(IINDEX(JOVER,JLOOP))+PVALUE(JLOOP)
!
!*    6.     Square of Orography
!            -------------------
!
    XSUMVAL2(IINDEX(JOVER,JLOOP))=XSUMVAL2(IINDEX(JOVER,JLOOP))+PVALUE(JLOOP)**2
!
!*    7.     Maximum orography in a subgrid square
!            -------------------------------------
!
    LSSQO(ISSOX(JOVER,JLOOP),ISSOY(JOVER,JLOOP),IINDEX(JOVER,JLOOP)) = .TRUE.
    XSSQO(ISSOX(JOVER,JLOOP),ISSOY(JOVER,JLOOP),IINDEX(JOVER,JLOOP)) = &
         MAX (  XSSQO(ISSOX(JOVER,JLOOP),ISSOY(JOVER,JLOOP),IINDEX(JOVER,JLOOP)) , PVALUE(JLOOP) )   
!
!
!*    8.     Maximum orography in the mesh
!            -----------------------------
!
    XMAX_ZS(IINDEX(JOVER,JLOOP))=MAX(XMAX_ZS(IINDEX(JOVER,JLOOP)),PVALUE(JLOOP))
!
!
!*    9.     Minimum orography in the mesh
!            -----------------------------
!
    XMIN_ZS(IINDEX(JOVER,JLOOP))=MIN(XMIN_ZS(IINDEX(JOVER,JLOOP)),PVALUE(JLOOP))
!
!
!
!
!*    10.    Orographic shadowing
!            -----------------------------
!

    ELSE IF (OSHAD==.TRUE.)THEN

      IF (FILEN_SHA=='YSLO')THEN
        NSIZE2(IINDEX(JOVER,JLOOP))=NSIZE2(IINDEX(JOVER,JLOOP)) + 1
      !for mean slope for orographic shadowing
        XSUMVAL4(IINDEX(JOVER,JLOOP))=XSUMVAL4(IINDEX(JOVER,JLOOP)) + PVALUE(JLOOP)/100.

      ELSE IF (FILEN_SHA=='YASP')THEN
      !for aspect for orographic shadowing

        NSIZE2(IINDEX(JOVER,JLOOP))=NSIZE2(IINDEX(JOVER,JLOOP)) + 1

        DO SECT=1,NFRAC_SHA
            FRACMIN=(360./NFRAC_SHA)*(SECT-1.)
            FRACMAX=(360./NFRAC_SHA)*(SECT)

            IF ((PVALUE(JLOOP)<FRACMAX) .AND. (PVALUE(JLOOP)>=FRACMIN))THEN
               NSIZE3(IINDEX(JOVER,JLOOP),SECT)=NSIZE3(IINDEX(JOVER,JLOOP),SECT) + 1

              IF (ABS(SLO_WORK(ZSLO_WORK(JLOOP)) - SLONODAT)>1.E-10)THEN
                XSUMVAL5(IINDEX(JOVER,JLOOP),SECT)=XSUMVAL5(IINDEX(JOVER,JLOOP),SECT) + &
                SLO_WORK(ZSLO_WORK(JLOOP))/100.
                NSIZE4(IINDEX(JOVER,JLOOP),SECT)=NSIZE4(IINDEX(JOVER,JLOOP),SECT) + 1
              END IF
  
              EXIT
  
            END IF

        END DO

      ELSE IF (FILEN_SHA=='YSVF')THEN
        NSIZE2(IINDEX(JOVER,JLOOP))=NSIZE2(IINDEX(JOVER,JLOOP)) + 1
      !for mean svf for orographic shadowing
        XSUMVAL4(IINDEX(JOVER,JLOOP))=XSUMVAL4(IINDEX(JOVER,JLOOP)) + PVALUE(JLOOP)/10.

      ELSE IF (FILEN_SHA=='YLHA')THEN
      !for calculation of A and B factor for local horizont angle for orographic shadowing
        NSIZE2(IINDEX(JOVER,JLOOP))=NSIZE2(IINDEX(JOVER,JLOOP)) + 1
        IF (PVALUE(JLOOP)==1)CYCLE
        IF (PVALUE(JLOOP)/100. < MINRSH(IINDEX(JOVER,JLOOP)))MINRSH(IINDEX(JOVER,JLOOP))=PVALUE(JLOOP)/100.
        IF (PVALUE(JLOOP)/100. > MAXRSH(IINDEX(JOVER,JLOOP)))MAXRSH(IINDEX(JOVER,JLOOP))=PVALUE(JLOOP)/100.
      END IF

    END IF
!
  END DO
!
ENDDO bloop

IF (LHOOK) CALL DR_HOOK('AVERAGE1_OROGRAPHY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AVERAGE1_OROGRAPHY
