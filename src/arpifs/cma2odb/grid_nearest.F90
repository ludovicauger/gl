SUBROUTINE GRID_NEAREST(YDGEOMETRY, LDTRANSFORM)
  
!**** *GRID_NEAREST* - FIND NEAREST GRID-POINT

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     FIND NEAREST GRID-POINT TO EACH OBS HAVING DISTRIBTYPE@INDEX = 1

!**   INTERFACE.
!**   ---------
!**   *CALL* * GRID_NEAREST()*  (FROM suobs)

!        Explicit arguments :


!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     16-Apr-2008  Alan Geer    Extension to multiple sensors 
!     11-Jun-2008  Alan Geer    Speed improvements 
!     14-Jul-2008  Alan Geer    Distance on sphere calculation was unstable
!                               for small distances: replace with Haversine.
!     10-Jun-2009  Alan Geer    Bug fixed: nearest latitude is not always the
!                               nearest point, so search second nearest too.
!     27-May-2009  Alan Geer    New algorithm for finding latitude band
!     14-Jul-2009  Anne Fouilloux Move this routine to ODB and generalize its usage
!     01-Feb-2011  G.Mozdzynski OOPS cleaning, use of derived type TCSGLEG
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
<<<<<<< HEAD:src/odb/cma2odb/grid_nearest.F90
  USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
=======
  USE PARKIND1 , ONLY : JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/grid_nearest.F90
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMDB
  USE YOMOBS
  USE YOMMP0   , ONLY : NPROC, MYPROC, NGPSET2PE, N_REGIONS_NS, N_REGIONS
  USE YOMCST   , ONLY : RPI, RA
  USE YOMNUMC  , ONLY : RDEGREE, RADIANS
  USE MPL_MODULE,ONLY : MPL_SEND, MPL_RECV, MPL_BARRIER, MPL_BROADCAST
  USE ODB_MODULE
  
  IMPLICIT NONE
  
  
TYPE(GEOMETRY), INTENT(IN)     :: YDGEOMETRY
  LOGICAL,INTENT(IN)              :: LDTRANSFORM
  
#include "getdb.intfb.h"
#include "putdb.intfb.h"
  
  REAL(KIND=JPRD),    PARAMETER   :: ZMAX_DIST = 9999999.0_JPRD
  
  INTEGER(KIND=JPIM)              :: NB_ROWS
  REAL(KIND=JPRD),    ALLOCATABLE :: PLATOBS(:)
  REAL(KIND=JPRD),    ALLOCATABLE :: PLONOBS(:)
  REAL(KIND=JPRD),    ALLOCATABLE :: KSEQNO(:)
  REAL(KIND=JPRD),    ALLOCATABLE :: POB_DIST_TO_GP(:)
    
  REAL(KIND=JPRD)                 :: ZLAT,ZLON,ZD,ZDPISNL
  INTEGER(KIND=JPIM)              :: IGPTOT(NPROC)
  INTEGER(KIND=JPIM)              :: OB_COUNT(NPROC)
  REAL(KIND=JPRD)                 :: ZDLON, ZDLAT, ZA, ZC
  REAL(KIND=JPRD)                 :: ZLAT_DIST(SIZE(YDGEOMETRY%YRCSGLEG%RLATIG))
  REAL(KIND=JPRD), ALLOCATABLE    :: ZOB_DIST(:,:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: IOB_TO(:,:),IOB_JROF(:,:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: IOB_SEQ(:,:)
  
  
  INTEGER(KIND=JPIM)              :: JA, JB, IGLOFF
  INTEGER(KIND=JPIM)              :: JLAT, JLON, JROF, JLATL, NLATS
  INTEGER(KIND=JPIM)              :: IPROC, JPROC, ITAG, JOBS
  INTEGER(KIND=JPIM)              :: IOBTOTG,IOB_COUNT_DIM,IGPTOTG
  INTEGER(KIND=JPIM)              :: J1,J2,II,JCLOSE
  REAL(KIND=JPRD)                 :: ZHOOK_HANDLE
  LOGICAL                         :: LL_FOUND, LTOP, LBOT
  INTEGER(KIND=JPIM)              :: INFO(0)
  INTEGER(KIND=JPIM)              :: IRET
  REAL(KIND=JPRD)                 :: ZARG
  
  !**   From radians to degrees & degrees to radians
  REAL(KIND=JPRD) :: RAD2DEG, DEG2RAD

  DEG2RAD(ZARG) = RADIANS * ZARG
  RAD2DEG(ZARG) = RDEGREE * ZARG
  
#include "openmp_obs.h"
  
  IF (LHOOK) CALL DR_HOOK('GRID_NEAREST',0,ZHOOK_HANDLE)
ASSOCIATE(NLOENG=>YDGEOMETRY%YRGEM%NLOENG, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NFRSTLAT=>YDGEOMETRY%YRMP%NFRSTLAT, NLSTLAT=>YDGEOMETRY%YRMP%NLSTLAT, &
 & NPTRFRSTLAT=>YDGEOMETRY%YRMP%NPTRFRSTLAT, NSTA=>YDGEOMETRY%YRMP%NSTA, NONL=>YDGEOMETRY%YRMP%NONL)
   
  CALL GETDB('GRID_DISTRIBUTE',0, NB_ROWS, INFO, 0, -1, -1, -1, -1, -1, -1)
  
  IF (NB_ROWS > 0 ) THEN
     ALLOCATE(PLATOBS(NB_ROWS))
     ALLOCATE(PLONOBS(NB_ROWS))
     ALLOCATE(KSEQNO(NB_ROWS))
     ALLOCATE(POB_DIST_TO_GP(NB_ROWS))
     
     IF (LDTRANSFORM) THEN
        DO JOBS=1,NB_ROWS
           PLATOBS(JOBS) = DEG2RAD(ROBHDR(JOBS, MDBLAT))
           PLONOBS(JOBS) = DEG2RAD(ROBHDR(JOBS, MDBLON))
        END DO
     ELSE
        DO JOBS=1,NB_ROWS
           PLATOBS(JOBS) = ROBHDR(JOBS, MDBLAT)
           PLONOBS(JOBS) = ROBHDR(JOBS, MDBLON)
        END DO
     END IF
     DO JOBS=1,NB_ROWS
        KSEQNO(JOBS)  = ROBHDR(JOBS, MDBONM)
     ENDDO
  END IF
     
     !*AFwrite(0,*) ' grid_nearest minlat,maxlat ', minval(PLATOBS(:)),maxval(PLATOBS(:)), &
     !*AF           ' minlon, maxlon ', minval(PLONOBS(:)), maxval(PLONOBS(:)),            &
     !*AF           ' minseqno, maxseqno ', minval(KSEQNO(:)), maxval(KSEQNO(:))
     
  OB_COUNT(MYPROC)=NB_ROWS
  
  IGPTOT(MYPROC)=NGPTOT
  
  ITAG=1
  
  ! Send to MYPROC = 1
  
  IF(MYPROC /= 1) THEN
     CALL MPL_SEND(OB_COUNT(MYPROC),&
          & KDEST=1,KTAG=ITAG,CDSTRING='GRID_NEAREST' )
     CALL MPL_SEND(IGPTOT(MYPROC),&
          & KDEST=1,KTAG=ITAG+1,CDSTRING='GRID_NEAREST' )
  ELSE
     DO IPROC=2,NPROC
        CALL MPL_RECV(OB_COUNT(IPROC),&
             & KSOURCE=IPROC,KTAG=ITAG,CDSTRING='GRID_NEAREST' )
        CALL MPL_RECV(IGPTOT(IPROC),&
             & KSOURCE=IPROC,KTAG=ITAG+1,CDSTRING='GRID_NEAREST' )
     ENDDO
  ENDIF
     
  IF(MYPROC == 1)THEN
     IOB_COUNT_DIM=MAXVAL(OB_COUNT)
  ELSE
     IOB_COUNT_DIM=OB_COUNT(MYPROC)
  ENDIF
  
  IF (NB_ROWS > 0) THEN   
     ALLOCATE(ZOB_DIST(IOB_COUNT_DIM,NPROC))
     ALLOCATE(IOB_TO(IOB_COUNT_DIM,NPROC))
     ALLOCATE(IOB_JROF(IOB_COUNT_DIM,NPROC))
     ALLOCATE(IOB_SEQ(IOB_COUNT_DIM,NPROC))
     
     IOB_TO=0
     IOB_JROF=0
     ZOB_DIST=ZMAX_DIST
     ROBHDR(:, MDB_GP_DIST) = -1 ! initialisation to -1
     ROBHDR(:, MDB_DISTRIBID_AT_HDR) = MYPROC  ! by default data remains on the same processor
     
     ! FOR EACH OBS LOOP ROUND ALL GP 
     
!    !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) & 
!    !$OMP& PRIVATE(JOBS,JA,IGLOFF,JB,NLATS,ZLAT_DIST,JCLOSE,JLATL,JLAT,ZLAT, &
!    !$OMP&         ZDPISNL,J1,J2,JLON,JROF,ZLON,ZDLON,ZDLAT,ZA,ZC,ZD,LL_FOUND, &
!    !$OMP&         LTOP, LBOT)
     DO JOBS = 1,OB_COUNT(MYPROC)
        
        ! Look for the requested observations only (distribtype=1); skip otherwise
!*AF        IF (ROBHDR(JOBS, MDB_DISTRIBTYPE_AT_HDR) /= 1 ) CYCLE
        
        !*AFwrite(0,*) ' N_REGIONS_NS',N_REGIONS_NS
        
        
        ! Loop through each distributed memory region of the globe
        DO JA=1,N_REGIONS_NS
           
           ! Locate the latitude band(s) in which this obs may fall
           ! The RLATIG array is guaranteed to extend to -1 and nlats+2
           
           !*AFwrite(0,*) "NFRSTLAT(JA)= ", NFRSTLAT(JA), ' NLSTLAT(JA) = ', NLSTLAT(JA)
           !*AFwrite(0,*) "PLATOBS(JOBS) = ", PLATOBS(JOBS), " YDGEOMETRY%YRCSGLEG%RLATIG(NFRSTLAT(JA)-1) ", &
           !*AFYRCSGLEG%RLATIG(NFRSTLAT(JA)-1), " PLATOBS(JOBS) = ", PLATOBS(JOBS) , &
           !*AF" YRCSGLEG%RLATIG(NLSTLAT(JA)+1)) = ", YDGEOMETRY%YRCSGLEG%RLATIG(NLSTLAT(JA)+1)
           IF(PLATOBS(JOBS) < YDGEOMETRY%YRCSGLEG%RLATIG(NFRSTLAT(JA)-1) .AND. &
                & PLATOBS(JOBS) > YDGEOMETRY%YRCSGLEG%RLATIG(NLSTLAT(JA)+1)) THEN
              IGLOFF=NPTRFRSTLAT(JA)-1 
              
              DO JB=1,N_REGIONS(JA)
                 NLATS = NLSTLAT(JA)-NFRSTLAT(JA)+1
                 ZLAT_DIST(1:NLATS) = PLATOBS(JOBS) - YDGEOMETRY%YRCSGLEG%RLATIG(NFRSTLAT(JA):NLSTLAT(JA))        
                 
                 ! Find closest and second closest latitude (where the gaussian
                 ! grid is staggered in longitude, the closest point may not be the
                 ! closest in latitude).
                 DO JCLOSE=1,2
                    JLATL = MINLOC(ABS(ZLAT_DIST(1:NLATS)),1)
                    ZLAT_DIST(JLATL) = ZMAX_DIST  ! Eliminate closest latitude for next iteration
                    
                    JLAT  = JLATL+NFRSTLAT(JA)-1
                    ZLAT = YDGEOMETRY%YRCSGLEG%RLATIG(JLAT)
                    !*AFwrite(0,*) 'JLAT = ', JLAT, ' NLOENG(JLAT) = ', NLOENG(JLAT)
                    ZDPISNL = 2.0_JPRD*RPI/REAL(NLOENG(JLAT),JPRD)
                    
                    J1=NSTA(IGLOFF+JLATL,JB)
                    J2=NSTA(IGLOFF+JLATL,JB)+NONL(IGLOFF+JLATL,JB)-1
                    
                    ! Find closest longitude
                    JLON = 1 + MODULO(NINT( (2.0_JPRD*RPI + PLONOBS(JOBS)) / ZDPISNL ), NLOENG(JLAT))
                    !*AFwrite(0,*) 'ZDPISNL = ', ZDPISNL, ' J1= ', J1, ' J2= ', J2, ' JLON = ', JLON
                    !*AFwrite(0,*) 'ZLON = ', ZLON, ' ZDPISNL = ', ZDPISNL
                    IF( JLON >= J1 .AND. JLON <= J2 ) THEN
                       
                       JROF = SUM(NONL(IGLOFF+1:IGLOFF+JLATL-1,JB)) + JLON - J1 +1
                       ZLON = ZDPISNL*REAL(JLON-1,JPRD)
                       
                       ! Haversine formula for distance on a sphere. Accurate for
                       ! small displacements. See also satrad/pre_screen/distance_between.F90
                       ZDLON = PLONOBS(JOBS) - ZLON
                       ZDLAT = PLATOBS(JOBS) - ZLAT
                       ZA = (SIN(ZDLAT/2.0_JPRD))**2 &
                            & + COS(PLATOBS(JOBS)) * COS(ZLAT) * (SIN(ZDLON/2.0_JPRD))**2
                       ZC = 2.0_JPRD * ASIN( MIN(1.0_JPRD,SQRT(ZA)) ) ! angular distance in radians
                       ZD = RA * ZC                    ! in metres
                       
                       !*AFwrite(0,*) 'ZD in grid_nearest ', ZD, ZOB_DIST(JOBS,MYPROC), &
                       !*AF           ' ZC = ', ZC, ' RA = ', RA           
                       LL_FOUND = (ZD < ZOB_DIST(JOBS,MYPROC))
                       
                       IF(LL_FOUND) THEN
                          ! NEED TO SAVE THIS TO ODB => DIST FROM AN OBS TO NEAREST GP
                          POB_DIST_TO_GP(JOBS)=ZD
                          ZOB_DIST(JOBS,MYPROC)=ZD
                          IOB_TO(JOBS,MYPROC)=NGPSET2PE(JA,JB)
                          IOB_JROF(JOBS,MYPROC)=JROF
                          IOB_SEQ(JOBS,MYPROC)=KSEQNO(JOBS)
                          ROBHDR(JOBS, MDB_GP_DIST) = ZD
                          ROBHDR(JOBS, MDB_GP_NUMBER) = JROF
                          ROBHDR(JOBS, MDB_DISTRIBID_AT_HDR) = IOB_TO(JOBS,MYPROC)
                       ENDIF
                    ENDIF
                 ENDDO ! JCLOSE
              ENDDO !JB
           ENDIF
        ENDDO !JA
     ENDDO !JOBS
!    !$OMP END PARALLEL DO
     
     
     DEALLOCATE(ZOB_DIST)
     DEALLOCATE(IOB_TO)
     DEALLOCATE(IOB_JROF)
     DEALLOCATE(IOB_SEQ)
     
     DEALLOCATE(PLATOBS)
     DEALLOCATE(PLONOBS)
     DEALLOCATE(KSEQNO)
     DEALLOCATE(POB_DIST_TO_GP)
     CALL PUTDB('GRID_DISTRIBUTE', 0, IRET, INFO, 0)
  END IF
  !write(0,*) nb_rows,'myproc  distribid, gp_dist, gp_number, distribtype'
  !do JOBS=1, nb_rows
  !  write(0,*) myproc, ': ', ROBHDR(JOBS,MDB_DISTRIBID_AT_HDR), &
  !             ROBHDR(JOBS,MDB_GP_DIST), ROBHDR(JOBS,MDB_GP_NUMBER), &
  !             ROBHDR(JOBS,MDB_DISTRIBTYPE_AT_HDR)
  !end do
  
END ASSOCIATE
  IF (LHOOK) CALL DR_HOOK('GRID_NEAREST',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE GRID_NEAREST
