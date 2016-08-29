SUBROUTINE RDCMEMIFS(klevs, kproma   ,& ! in: soil levels, profiles
            & cmem_var               ,& ! inout : CMEM variables
            & phys_sm_fw             ,& ! in: soil moisture 
            & phys_st_fw             ,& ! in: soil temperature
            & phys_skt_fw            ,& ! in: skin temperature
            & phys_t2m_fw            ,& ! in: 2m temperature
            & phys_tlk_fw            ,& ! in: mixed-layer lake temperature
            & phys_sndt_fw           ,& ! in: snow density
            & phys_sndp_fw           ,& ! in: snow depth
            & phys_laih_fw           ,& ! in: LAI high vegetation
            & phys_lail_fw           ,& ! in: LAI low vegetation
            & phys_fch_fw            ,& ! in: fraction cover high vegetation
            & phys_fcl_fw            ,& ! in: fraction cover low vegetation
            & phys_vegth_fw          ,& ! in: high vegetation type
            & phys_vegtl_fw          ,& ! in: low vegetation type
            & phys_or_fw             ,& ! in: geopotential at surface (orography)
            & phys_lsm_fw            ,& ! in: land-sea mask
            & phys_stp_fw            ,& ! in: soil type
            & phys_ang_fw)              ! in: incidence angle


! Purpose :
! -------
!     Read input data for cmem from IFS model physics in grid-points
   
! Externals :
! ---------

! Internal datafields :
! -------------------
  
! Author :
!     Thomas Holmes   ECMWF     06-09-06
! Revised:
!     Patricia de Rosnay  01-10-2007
!     Joaquin Munoz Sabater Feb. 2010  - IFS interface
!------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN, ONLY : NULOUT
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : CIDVEG, CITVEG, CIATM,  LGPRINT,CNAMEID, LOFIELDEXP, nobs_atm,PPG, &
                    & LOMASK_OCEAN, LOMASK_AUTO, CFINOUT

IMPLICIT NONE

!* IN/OUTPUT
!
 INTEGER(KIND=JPIM), INTENT(IN)     :: klevs, kproma
 TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
 REAL   (KIND=JPRB), INTENT(IN), DIMENSION (kproma,klevs) ::  phys_sm_fw, phys_st_fw
 REAL   (KIND=JPRB), INTENT(IN), DIMENSION (kproma)       ::  phys_skt_fw, phys_t2m_fw, phys_tlk_fw,&
                                 & phys_sndt_fw, phys_sndp_fw, phys_laih_fw, phys_lail_fw, phys_fch_fw, &
                                 & phys_fcl_fw, phys_or_fw, phys_lsm_fw, phys_ang_fw
 INTEGER(KIND=JPIM), INTENT(IN), DIMENSION (kproma)       ::  phys_vegth_fw, phys_vegtl_fw, phys_stp_fw 

INTEGER(KIND=JPIM) :: i, N, isoiltype
REAL(KIND=JPRB) :: rvcov(0:20)
REAL(KIND=JPRB) :: rvlai(0:20)
REAL(KIND=JPRB) :: b(0:7)
REAL(KIND=JPRB) :: b1(0:7)
REAL(KIND=JPRB) :: b2(0:7)
REAL(KIND=JPRB) :: b3(0:7)
REAL(KIND=JPRB) :: VWC(0:7)
REAL(KIND=JPRB) :: ZNrh(0:7)
REAL(KIND=JPRB) :: ZNrv(0:7)
REAL(KIND=JPRB) :: Ztth(0:7)
REAL(KIND=JPRB) :: Zttv(0:7)
REAL(KIND=JPRB) :: Zhr(0:7)
REAL(KIND=JPRB) :: Zw_eff(0:7,2)
INTEGER(KIND=JPIM) :: RVTV(0:20)

REAL(KIND=JPRB),ALLOCATABLE :: cvegl(:), cvegh(:)
REAL(KIND=JPRB),ALLOCATABLE :: fbare(:)  
REAL(KIND=JPRB),ALLOCATABLE :: fvegl(:)  
REAL(KIND=JPRB),ALLOCATABLE :: fvegh(:)    
REAL(KIND=JPRB),ALLOCATABLE :: sncov(:)

REAL(KIND=JPRB) ::  zdoy,zsand,zclay, zfZ,zfTVL,zfTVH,zfvegl,zfvegh,zfwater,zlaiH

! Local variables (structure type) : ******************************************
! Atmosphere:
   REAL(KIND = JPRB),POINTER :: fZ (:)
   REAL(KIND = JPRB),POINTER :: fs_tatm (:,:)
   REAL(KIND = JPRB),POINTER :: fs_spres (:)
   REAL(KIND = JPRB),POINTER :: fs_R (:,:)
   REAL(KIND = JPRB),POINTER :: z_atm (:)
   REAL(KIND = JPRB),POINTER :: r_atm (:)
! General fields
  REAL(KIND = JPRB),POINTER :: ftair(:) 
  REAL(KIND = JPRB),POINTER :: ftveg(:) 
  REAL(KIND = JPRB),POINTER :: ftsurf(:) 
  REAL(KIND = JPRB),POINTER :: ftdeep(:) 
  REAL(KIND = JPRB),POINTER :: fsnowd(:) 
  REAL(KIND = JPRB),POINTER :: frsnow(:) 
  INTEGER(KIND=JPIM),POINTER :: mask(:)   
  INTEGER(KIND=JPIM),POINTER :: fTVL(:)
  INTEGER(KIND=JPIM),POINTER :: fTVH(:)
  REAL(KIND = JPRB),POINTER :: ftfrac(:,:)  
  REAL(KIND = JPRB),POINTER :: fs_laiL(:)
  REAL(KIND = JPRB),POINTER :: ftl2(:)
  REAL(KIND = JPRB),POINTER :: ftskin(:)
  REAL(KIND = JPRB),POINTER :: ftlake(:)
  REAL(KIND = JPRB),POINTER :: fwc(:)
  REAL(KIND = JPRB),POINTER :: fwc2(:)
  REAL(KIND = JPRB),POINTER :: fwc3(:)
  REAL(KIND = JPRB),POINTER :: fsand(:)
  REAL(KIND = JPRB),POINTER :: fclay(:)
  REAL(KIND = JPRB),POINTER :: fwater(:)
  INTEGER(KIND = JPIM)      :: JJ
!
#include "abor_cmem.h"
#include "vegtable.h"

!------------------------------------------------------------------------------
! 0. Define pointers:
!----------------------------
! Atmosphere
         fZ => cmem_var % atmos % fZ
    fs_tatm => cmem_var % atmos % fs_tatm
   fs_spres => cmem_var % atmos % fs_spres
       fs_R => cmem_var % atmos % fs_R
      z_atm => cmem_var % atmos % z_atm
      r_atm => cmem_var % atmos % r_atm
! General fields
        ftair => cmem_var % ftair
        ftveg => cmem_var % ftveg 
       ftsurf => cmem_var % ftsurf 
       ftdeep => cmem_var % ftdeep 
       fsnowd => cmem_var % fsnowd
       frsnow => cmem_var % frsnow
         mask => cmem_var % mask
         ftVL => cmem_var % ftVL
         ftVH => cmem_var % ftVH
       ftfrac => cmem_var % ftfrac
      fs_laiL => cmem_var % fs_laiL
         ftl2 => cmem_var % ftl2
       ftskin => cmem_var % ftskin 
       ftlake => cmem_var % ftlake
          fwc => cmem_var % fwc
         fwc2 => cmem_var % fwc2
         fwc3 => cmem_var % fwc3
        fsand => cmem_var % fsand
        fclay => cmem_var % fclay
       fwater => cmem_var % fwater 

            JJ = cmem_var % JJ
!
!Define default mask
!
mask(:) = 1_JPIM

! Define dimension space
  N = kproma
!

!------------------------------------------------------------------------
! 1.  Read soil moisture, temperature and snow data stored in grid-point 
!------------------------------------------------------------------------

DO JJ = 1,N
     fwc(JJ) = phys_sm_fw(JJ,1)
    fwc2(JJ) = phys_sm_fw(JJ,2) 
    fwc3(JJ) = phys_sm_fw(JJ,3) 
  ftskin(JJ) = phys_skt_fw(JJ)
  ftlake(JJ) = phys_tlk_fw(JJ)
  ftsurf(JJ) = phys_st_fw(JJ,1) 
    ftl2(JJ) = phys_st_fw(JJ,2) 
  ftdeep(JJ) = phys_st_fw(JJ,3) 
  fsnowd(JJ) = phys_sndp_fw(JJ)
  frsnow(JJ) = phys_sndt_fw(JJ)
ENDDO 

fsnowd(:) = MAX(1.e-2_JPRB,fsnowd(:))
WHERE(fsnowd == 1.e-2_JPRB) fsnowd(:) = 0.0

! Update the mask to eliminate unrealistic points
   SELECT CASE (LOMASK_AUTO)
   CASE (.True.)
     WHERE (ftsurf <100.0_JPRB .or. ftl2 < 100.0_JPRB .or. ftdeep < 100.0_JPRB .or. &
     & ftskin < 100.0_JPRB .or. ftlake < 100.0_JPRB) mask = 0_JPIM  ! unrealistic temperature
     WHERE (fwc < 0.0_JPRB .or. fwc2 < 0.0_JPRB .or. fwc3 < 0.0_JPRB ) mask = 0_JPIM  ! Unrealistic SM
   CASE (.False.)
     ! in case we don't mask unrealistic values, ensure sm is positive
     fwc = MAX(0.0_JPRB, fwc)
     fwc2 = MAX(0.0_JPRB, fwc2)
     fwc3 = MAX(0.0_JPRB, fwc3)
   END SELECT


!--------------------------------------------------------------
! 2.  Read soil and vegetation input files stored in grid-point
!--------------------------------------------------------------

! 2.1 Read data texture and vegetation types
!---------------------------------------------

  ALLOCATE (fbare(N))
  ALLOCATE (fvegl(N))
  ALLOCATE (fvegh(N))
  ALLOCATE (cvegl(N))
  ALLOCATE (cvegh(N))
  ALLOCATE (sncov(N))

  ! default vegetation cover is 100 % on vegetated tiles
  cvegh(:) = 1.0_JPRB
  cvegl(:) = 1.0_JPRB



SELECT CASE (LOFIELDEXP)
  CASE (.TRUE.)  ! Field experiment
       !
       CALL ABOR_CMEM('Please, set your LOFIELDEXP in input file to .FALSE.')  
       !
  CASE (.FALSE.)  ! Field experiment
       !
       ! Surface conditions vary
        DO JJ = 1,N
           isoiltype = phys_stp_fw(JJ)
              fZ(JJ) = phys_or_fw(JJ)
              ! Convert geopotential at surface from (m2/s2) to height (km):    
              IF (CFINOUT == 'IFS') THEN
                fZ(JJ) = fZ(JJ) / 1000._JPRB ! Instead of geopotential, using IFS orography data is retrieved in m.
                ELSE
                fZ(JJ) = fZ(JJ) / 1000._JPRB / PPG
              ENDIF
         ! Ad-hoc sand and clay fractions based on the Van-Genuchten triangle
         SELECT CASE (isoiltype)
           CASE (0)  ! Sea
              fsand(JJ) = 0 
              fclay(JJ) = 0
           CASE (1)  ! Coarse
              fsand(JJ) = 82 
              fclay(JJ) = 10
           CASE (2)  ! Medium
              fsand(JJ) = 43 
              fclay(JJ) = 18
           CASE (3)  ! Medium-fine
              fsand(JJ) = 13
              fclay(JJ) = 17
           CASE (4)  ! Fine
              fsand(JJ) = 33
              fclay(JJ) = 45
           CASE (5)  ! Very fine
              fsand(JJ) = 20
              fclay(JJ) = 70
           CASE (6)  ! Organique
              fsand(JJ) = 20
              fclay(JJ) = 70
           CASE (7)  ! Tropical-organique
              fsand(JJ) = 43
              fclay(JJ) = 18
           CASE DEFAULT
              CALL ABOR_CMEM('Soil type should be between 1 and 7')
          END SELECT


       ENDDO
       !
       SELECT CASE (CIDVEG)
         !
         CASE ('Tessel')
           !
           ! WRITE(NULOUT,*) 'Read forcing_cmem_veg-tessel'
           DO JJ = 1,N
               fTVL(JJ)   = phys_vegtl_fw(JJ)
               fTVH(JJ)   = phys_vegth_fw(JJ)
               fvegl(JJ)  = phys_fcl_fw(JJ)
               fvegh(JJ)  = phys_fch_fw(JJ)
               fwater(JJ) = 1 - phys_lsm_fw(JJ)
           ENDDO

         ! 
         CASE ('Ecoclimap')
           ! 
           ! WRITE(NULOUT,*) 'If using ECOCLIMAP, this needs to be changed!'
           !
           DO JJ = 1,N
               fTVL(JJ)   = phys_vegtl_fw(JJ)
               fTVH(JJ)   = phys_vegth_fw(JJ)
               fvegl(JJ)  = phys_fcl_fw(JJ)
               fvegh(JJ)  = phys_fch_fw(JJ)
               fwater(JJ) = 1 - phys_lsm_fw(JJ)   
           ENDDO
           !
           WHERE ( fTVL > 7_JPIM .and. fwater(:) <  0.5_JPRB ) fTVL = 4_JPIM  ! Defaults low vegetation is grass
           WHERE ( fTVL > 7_JPIM .and. fwater(:) >= 0.5_JPRB ) fTVL = 0_JPIM  ! No vegetation on  water pixel
           WHERE ( fTVH > 7_JPIM .and. fwater(:) <  0.5_JPRB ) fTVH = 1_JPIM  ! Defaults low vegetation is grass
           WHERE ( fTVH > 7_JPIM .and. fwater(:) >= 0.5_JPRB ) fTVH = 0_JPIM  ! No vegetation on  water pixel
           ! 
       END SELECT
!
!
END SELECT  ! LOFIELDEXP


! 2.2  Read lai 
!--------------


SELECT CASE (CIDVEG)
   ! 
   CASE ('Ecoclimap')
    !
    DO JJ = 1,N
       fs_laiL(JJ) = phys_lail_fw(JJ)  
       zlaiH       = phys_laih_fw(JJ)  
    ENDDO
    !
    CASE ('Tessel')
    !
    CALL VEGTABLE (RVLAI,RVCOV,RVTV,b,VWC,b1,b2,b3,ZNrh,ZNrv,Ztth,Zttv,Zhr,Zw_eff)
    DO JJ = 1,N
      fs_laiL(JJ) = phys_lail_fw(JJ)
      zlaiH       = phys_laih_fw(JJ)
    ENDDO
    !fs_laiL(:) = rvlai(fTVL(:))
    ! TESSEL vegetation map needs to account for bare soil
    ! Once LAI is computed, convert to ECOCLIMAP
    cvegl(:) = rvcov(fTVL(:)) 
    cvegh(:) = rvcov(fTVH(:))  
    ! Convert model vegetation types to CMEM vegetation requirement
    fTVL(:) = RVTV(fTVL(:))
    fTVH(:) = RVTV(fTVH(:))
    !
END SELECT


! 2.3  Calculate tile fractions
!------------------------------

    fvegl(:) =  fvegl(:) * cvegl(:)      
    fvegh(:) =  fvegh(:) * cvegh(:)
    fbare(:) = 1. - fvegl(:) - fvegh(:)  

    ! Snow cover on land tiles

    WHERE (  fsnowd(:) > 0.0_JPRB) sncov(:) = 1.0_JPRB  
    WHERE (  fsnowd(:) <= 0.0_JPRB) sncov(:) = 0.0_JPRB  


    ftfrac(:,1) = fbare(:) * (1. - fwater(:)) * (1.-sncov(:)) ! bare soil 
    ftfrac(:,2) = fbare(:) * (1. - fwater(:)) * sncov(:)      ! bare soil with snow   
    ftfrac(:,3) = fvegl(:) * (1. - fwater(:)) * (1.-sncov(:)) ! low veg
    ftfrac(:,4) = fvegl(:) * (1. - fwater(:)) * sncov(:)      ! low veg with snow
    ftfrac(:,5) = fvegh(:) * (1. - fwater(:)) * (1.-sncov(:)) ! high veg
    ftfrac(:,6) = fvegh(:) * (1. - fwater(:)) * sncov(:)      ! high veg with snow
    ftfrac(:,7) = fwater(:)                                ! water


   SELECT CASE (LOMASK_OCEAN)
       CASE (.True.)
        WHERE ( fwater(:) >= 0.5 )  mask(:) = 0.0_JPRB
    END SELECT



  DEALLOCATE (fbare)
  DEALLOCATE (fvegl)
  DEALLOCATE (fvegh)
  DEALLOCATE (cvegl)
  DEALLOCATE (cvegh)
  DEALLOCATE (sncov)
  

!-------------------------------------------------------------------
! 5.  Read atmospheric temperature input  (Only CASE CITVEG = 'Tair' or CASE CIATM = 'Pellarin')
!-------------------------------------------------------------------


SELECT CASE (CITVEG)
   !
   CASE ('Tair')
     !
     DO JJ = 1, N
        ftair(JJ) = phys_t2m_fw(JJ)
     ENDDO
     !
     ftveg(:) = ftair(:)

!    Update the mask to eliminate unrealistic points
     SELECT CASE (LOMASK_AUTO)
       CASE (.True.)
       WHERE (ftveg < 100.0_JPRB ) mask = 0_JPIM  ! Unrealistic Temperature
     END SELECT
!
   CASE ('Tsurf')
     !
     ftveg(:) = ftsurf(:)
     !
END SELECT
!
SELECT CASE (CIATM)
   ! 
   CASE ('Liebe')
        CALL ABOR_CMEM('Please, for use in IFS, use CIATM=Pellarin or CIATM=Ulaby')
   !
   CASE ('Pellarin', 'Ulaby')
     !
     DO JJ = 1, N
        ftair(JJ) = phys_t2m_fw(JJ)
     ENDDO

     !
!    Update the mask to eliminate unrealistic points
      SELECT CASE (LOMASK_AUTO)
       CASE (.True.)
       WHERE (ftair < 100.0_JPRB ) mask = 0_JPIM  ! Unrealistic Temperature
      END SELECT
!
END SELECT
!
 cmem_var % JJ = JJ
!         
END SUBROUTINE RDCMEMIFS
