!
!!! compilaton on Cray (cca):
!!!   ftn -hfp0   *.f90  $GRIB_API_INCLUDE $GRIB_API_LIB -o mycode_gribapi.exe

!!! compilation on IBM:
!!! xlf  -O3 -qstrict -qarch=auto -qtune=auto -qnohot  *.f  $GRIB_API_INCLUDE $GRIB_API_LIB -o ~/0001/cluster_00/grib_api/test_clst_gribapi.ex
!!!  -o aaa.exe

! Code converted using TO_F90 by Alan Miller
! Date: 2012-10-02  Time: 15:00:36


PROGRAM cluster

USE glkind,   ONLY : jpim,jprb
USE grib_api, ONLY : grib_close_file,grib_get,grib_get_size, &
                     grib_new_from_file,grib_new_from_samples, &
                     grib_open_file,grib_release

implicit none

! Imported Array Variables with intent (in):


INTEGER(KIND=jpim) :: ngp, nlev, nstep, ndim, nem, nvar
INTEGER(KIND=jpim) :: ncl, iens, igp
INTEGER(KIND=jpim) :: ilev, jlev, klev, istep, jstep, kstep, ivar, jvar, kvar
INTEGER(KIND=jpim) :: iug, igrib1, iret1, mgrib, numberOfValues, lag, iem, i, j, ic, igrib, iswp, indt, ind
INTEGER(KIND=jpim) :: oparamId, ostep, olevel, omember, ipoints, jpoints, delta_j
INTEGER(KIND=jpim) :: ipippo, iiimax, iline,iadd

! Local parameters:
INTEGER(KIND=jpim), PARAMETER :: nstepmax = 3
INTEGER(KIND=jpim), PARAMETER :: nens = 1
INTEGER(KIND=jpim), PARAMETER :: nclmax = 51
INTEGER(KIND=jpim), PARAMETER :: method = 2
INTEGER(KIND=jpim), PARAMETER :: mode = 3

! Local scalars:
CHARACTER (LEN=90) :: ctrlfile
CHARACTER (LEN=90) :: FILE
CHARACTER (LEN=90) :: pertfile
CHARACTER (LEN=90) :: chmeth (2)
CHARACTER (LEN=90) :: chmode (3)

DATA         chmeth /" WARD'S ALGORITHM", ' COMPLETE LINKAGE'/
DATA         chmode /' MINIMIZE INTERNAL DISTANCE',  &
    ' MAXIMIZE EXTERNAL DISTANCE', ' MINIMIZE INT/EXT RATIO    '/

! Local arrays:
INTEGER :: iyear  ( nens )
INTEGER :: imonth ( nens )
INTEGER :: iday   ( nens )
INTEGER :: itime  ( nens )
INTEGER :: ilead  ( nens )

INTEGER :: lstep  ( nstepmax, nens )


INTEGER, dimension(:,:), allocatable :: ixc
INTEGER, dimension(:), allocatable :: nxc
INTEGER, dimension(:), allocatable :: irc

INTEGER, dimension(:), allocatable :: lvar
INTEGER, dimension(:), allocatable :: llev

REAL(KIND=jprb), dimension(:), allocatable    ::  values
REAL(KIND=jprb), dimension(:), allocatable    ::  x,xt,z
REAL(KIND=jprb), allocatable :: w(:)
REAL(KIND=jprb), dimension(:,:), allocatable :: dx
REAL(KIND=jprb) :: var    ( nclmax+1 )
REAL(KIND=jprb) :: r0, rd, wt, rlat_first,rlat_end,rlon_first,rlon_end,varexp

LOGICAL :: data_found,lprint=.FALSE.

!----------------------------------------------------------------------
!  [1.0] Get ensemble forecasts
!----------------------------------------------------------------------
!cc Read the number of ensemble members in the input file:
READ(99,*) nem

allocate(ixc(nem*nens,nem*nens))
allocate(nxc(nem*nens))
allocate(irc(nem*nens))
allocate(dx(nem*nens,nem*nens))

!cc Read number of clusters
READ(99,*) ncl
IF (ncl <= 0.OR.ncl > nclmax) THEN
   PRINT *, 'Wrong number of clusters:',ncl
   CALL abort
END IF

! Read the ensemble info
DO iens=1,nens
   READ(99,'(a)')ctrlfile
   READ(99,'(a)')pertfile
!cc
!cc  modifications so that the program runs whatever the path is
!cc
   FILE=ctrlfile
   DO WHILE (INDEX(FILE,'/') /= 0)
      FILE=FILE(INDEX(FILE,'/')+1:)
   END DO
  
   READ(FILE,'(i4,i2,i2,i2)') iyear(iens)  &
        ,imonth(iens) ,iday(iens)  &
        ,itime(iens)
  
   READ(99,'(i2)')nstep
   DO istep=1,nstep
      READ(99,'(i3)')lstep(istep,iens)
   END DO
   READ(99,'(i2)')ilead(iens)
   READ(99,'(i2)')nlev
   allocate(llev(nlev)) 
   
   DO ilev=1,nlev
      READ(99,'(i3)')llev(ilev)
   END DO

   
   READ(99,'(i2)')nvar

   allocate(lvar(nvar)) 
   
   DO ivar=1,nvar
      READ(99,'(i3)')lvar(ivar)
   END DO

   
   WRITE(6,*)'Levels    :',llev(1:nlev)
   WRITE(6,*)'Parameters:',lvar
   WRITE(6,*)'Steps     :',lstep(1:nstep,iens)
   WRITE(6,*)'Lead      :',ilead(iens)
  
! set the number of levels, time steps, parameters
   klev=0
   DO ilev=1,nlev
      IF(llev(ilev) /= -1)klev=klev+1
   END DO
   kstep=0
   DO istep=1,nstep
      IF(lstep(istep,iens) /= -1)kstep=kstep+1
   END DO
   kvar=0
   DO ivar=1,nvar
      IF(lvar(ivar) /= -1)kvar=kvar+1
   END DO
   mgrib=kstep*klev*kvar
   IF(mgrib == 0)GO TO 500
  
! read ensemble **************** (control forecasts) *************
  
   WRITE (*,*) 'open ctrlfile of ens', iens
   CALL grib_open_file(iug, ctrlfile,'r')
!          a new grib message is loaded from file
!          iug is the grib id to be used in subsequent calls
   
  
   iadd = 0
   CALL grib_new_from_file(iug,igrib1, iret1)
   DO WHILE ( iret1 == 0 )
     CALL grib_get(igrib1,'paramId',oparamid)
     CALL grib_get(igrib1,'level',olevel)
     CALL grib_get(igrib1,'step',ostep)
     CALL grib_get_size(igrib1,'values',numberOfValues) ! get array size

     IF ( .NOT. allocated(x) ) THEN
      ! get also info about the grid, lat and lon (will be used later on)
      CALL grib_get(igrib1, 'latitudeOfFirstGridPointInDegrees' , rlat_first)
      CALL grib_get(igrib1, 'latitudeOfLastGridPointInDegrees' , rlat_end  )
      CALL grib_get(igrib1, 'longitudeOfFirstGridPointInDegrees' , rlon_first)
      CALL grib_get(igrib1, 'longitudeOfLastGridPointInDegrees'  , rlon_end  )
      CALL grib_get(igrib1, 'jDirectionIncrement' , delta_j)
      CALL grib_get(igrib1, 'numberOfPointsAlongAMeridian' , jpoints)
      CALL grib_get(igrib1, 'numberOfPointsAlongAParallel' , ipoints)

      ngp   = numberOfValues
      ndim  =  ngp*nvar*nlev*nstepmax*nem*nens  
      allocate (x(ndim),xt(ndim),z(ndim))
      allocate (w(ndim))
      allocate(values(ngp))
     ENDIF

     IF ( ngp /= numberOfValues ) CALL abort

     CALL grib_get(igrib1,'values',values) ! get array data values
     DO ivar=1,nvar
         IF(lvar(ivar) == oparamid)THEN
            jvar=ivar
            DO ilev=1,nlev
               IF(llev(ilev) == olevel)THEN
                  jlev=ilev
                  DO istep=1,nstep
                     IF(lstep(istep,iens) == ostep)THEN
                        jstep=istep
                        GO TO 100
                     END IF
                  END DO
                  GO TO 200
               END IF
            END DO
            GO TO 200
         END IF
     END DO
     GO TO 200
100  CONTINUE

     iadd = iadd + 1 
     IF ( lprint ) write (*,*) ' READ:',iadd,lvar(jvar),llev(jlev),lstep(jstep,iens)
     lag=(jstep-1)*ngp + &
         (jlev -1)*kstep*ngp + &
         (jvar -1)*klev*kstep*ngp + &
         (iens -1)*nem*kvar*klev*kstep*ngp

     DO igp=1,ngp
        x(igp+lag)=values(igp)
     END DO
!cc            write (*,*) 'test of values', x(100), x(2991+100)
200  CONTINUE
     CALL grib_new_from_file(iug,igrib1, iret1)
   END DO
   CALL grib_release(igrib1)
   CALL grib_close_file(iug) !!! close ctrlfile
   WRITE (*,*) 'end of read ctrlfile of ens', iens

   WRITE(6,*)'Fields (read/expected)',iadd,nvar*nstep*nlev
   IF ( iadd /= nvar*nstep*nlev ) CALL abort
  
! read ensemble (perturbed forecasts) ********* (perturbed forecasts) *********
   
   WRITE (*,*) 'open pertfile of ens', iens
  
   CALL grib_open_file(iug, pertfile,'r')
  
   iadd = 0
   CALL grib_new_from_file(iug,igrib1, iret1)
   SEARCH : DO WHILE ( iret1 == 0 )

         CALL grib_get(igrib1,'paramId',oparamid)
         CALL grib_get(igrib1,'level',olevel)
         CALL grib_get(igrib1,'step',ostep)
         CALL grib_get(igrib1,'perturbationNumber',omember)
         CALL grib_get_size(igrib1,'values',numberOfValues)
         IF ( ngp /= numberOfValues ) CALL abort

         CALL grib_get(igrib1,'values',values)
         data_found = .FALSE.
         CHECK_ALL : DO ivar=1,nvar
            IF(lvar(ivar) == oparamid)THEN
               jvar=ivar
               DO ilev=1,nlev
                  IF(llev(ilev) == olevel)THEN
                     jlev=ilev
                     DO istep=1,nstep
                        IF(lstep(istep,iens) == ostep)THEN
                           jstep=istep
                           data_found = .TRUE.
                           EXIT CHECK_ALL
                        END IF
                     END DO
                  END IF
               END DO
            END IF
         END DO CHECK_ALL

         IF ( data_found ) THEN

         iadd = iadd + 1 
         IF ( lprint ) WRITE (*,*) ' READ:',iadd,lvar(jvar),llev(jlev),lstep(jstep,iens), omember
         lag=(jstep-1)*ngp + &
             (jlev -1)*kstep*ngp + &
             (jvar -1)*klev*kstep*ngp + &
             (iens -1)*nem*kvar*klev*kstep*ngp + &
             omember*kvar*klev*kstep*ngp
         
         DO igp=1,ngp
            x(igp+lag)=values(igp)
         END DO

         ENDIF 

         CALL grib_new_from_file(iug,igrib1, iret1)
   END DO SEARCH
   CALL grib_release(igrib1)
   CALL grib_close_file(iug) !!! close pertlfile
   WRITE (*,*) 'end of read pertfile of ens', iens
   WRITE(6,*)'Fields (read/expected)',iadd,nvar*nstep*nlev*(nem-1)
   IF ( iadd /= nvar*nstep*nlev*(nem-1) ) CALL abort
END DO
!!!!!CLOSE(99)

!----------------------------------------------------------------------
! [2.0] Standardisation of variables
!----------------------------------------------------------------------
!
DO ivar=1,kvar
   DO ilev=1,klev
      DO istep=1,kstep
         DO iem=1,nem*nens

            lag=(istep-1)*ngp + & 
                (ilev -1)*kstep*ngp + &
                (ivar -1)*klev*kstep*ngp + &
                (iem  -1)*kvar*klev*kstep*ngp

            DO igp=1,ngp
               xt(igp+(iem-1)*ngp)=x(igp+lag)
            END DO
         END DO
         CALL stdv(ngp*nem*nens,xt,z)
         DO iem=1,nem*nens
            lag=(istep-1)*ngp + &
                (ilev -1)*kstep*ngp + &
                (ivar -1)*klev*kstep*ngp + &
                (iem  -1)*kvar*klev*kstep*ngp
            DO igp=1,ngp
               x(igp+lag)=z(igp+(iem-1)*ngp)
            END DO
         END DO
      END DO
   END DO
END DO


!----------------------------------------------------------------------
!  [3.0] Cluster analysis
!----------------------------------------------------------------------
WRITE (*,*) 'clst ana'
WRITE (*,*) 'rlat and delta ', rlat_first, delta_j
!!! ksec2(2)  points along a parallel   ipoints
!!! ksec2(3)  point along meridian      jpoints
!!! ksec2(4)  latitude  1st grid point   rlat_first
!!! ksec2(5)  longitude 1st grid point   rlon_first
!!! ksec2(7)  latitude  last grid point  rlat_end
!!! ksec2(8)  longitude last grid point  rlon_end
!!! ksec2(10) j direction increment     delta_j
!
! compute meridional weights
r0=REAL(rlat_first)*(ASIN(1._jprb)/90._jprb)
rd=REAL(delta_j)/1000._jprb*(ASIN(1._jprb)/90._jprb)
write(*,*)'checks on r0,rd and ksec, f90, grib_api '  &
     , r0, rd, ipoints,jpoints,rlat_first*1000._jprb, delta_j
!r0=REAL(ksec2( 4))/1000.*(ASIN(1.)/90.)
!rd=REAL(ksec2(10))/1000.*(ASIN(1.)/90.)
wt=0._jprb
DO j=1,jpoints
   DO i=1,ipoints
      igp=i+(j-1)*ipoints
      w(igp)=COS(r0-rd*(j-1))
   END DO
   wt=wt+COS(r0-rd*(j-1))
END DO
!!!write (*,*) 'ciao1 f90, grib_api, wt,w(100) ',wt, w(100)
DO j=1,jpoints
   DO i=1,ipoints
      igp=i+(j-1)*ipoints
      w(igp)=w(igp)/wt
   END DO
END DO
DO igrib=2,mgrib
   lag=(igrib-1)*ngp
   DO igp=1,ngp
      w(igp+lag)=w(igp)
   END DO
END DO
!!!write (*,*) 'ciao2 f90, grib_api, wt,w(100) ',wt, w(100)

! transpose of x
DO iem=1,nem*nens
   DO igp=1,ngp*mgrib
      ind=igp+(iem-1)*ngp*mgrib
      indt=iem+(igp-1)*nem*nens
      xt(indt)=x(ind)
   END DO
END DO
!!!write (*,*) 'ciao3 f77, grib_api, xt(100) ' , xt(100)

! hierarchical routine of clustering
IF(method == 1)THEN
   CALL wards(nem*nens,ngp*mgrib,xt,w,dx, ixc,nxc,ncl)
   DO iem=1,nem*nens
      DO igp=1,ngp*mgrib
         ind=igp+(iem-1)*ngp*mgrib
         indt=iem+(igp-1)*nem*nens
         xt(indt)=x(ind)
      END DO
   END DO
ELSE IF(method == 2)THEN
   CALL clink(nem*nens,ngp*mgrib,x,w,dx, ixc,nxc,ncl)      !!! it was xt
END IF

! statistics of clusters
CALL cstat(nem*nens,ngp*mgrib,xt,w, ixc,nxc,ncl,var)

! selection of representative members
CALL selrm(nem*nens,ngp*mgrib,x,w,dx, ncl,ixc,nxc,irc,mode)

! sort of elements
DO ic=1,ncl
   DO i=1,nxc(ic)-1
      DO j=i+1,nxc(ic)
         IF(ixc(i,ic) > ixc(j,ic))THEN
            iswp=ixc(i,ic)
            ixc(i,ic)=ixc(j,ic)
            ixc(j,ic)=iswp
         END IF
      END DO
   END DO
END DO

deallocate (x,xt,z,w,values)
!----------------------------------------------------------------------
!  [4.0] Report of results
!----------------------------------------------------------------------

PRINT 1000, chmeth(method)
PRINT 1010, chmode(mode)

DO iens=1,nens
   PRINT 1015, iens
   PRINT 1020, iyear(iens),imonth(iens),iday(iens),itime(iens)
   PRINT 1030, (lstep(istep,iens),istep=1,nstep)
END DO

PRINT 1040, REAL(rlat_first),REAL(rlat_end)  &
     ,  REAL(rlon_first),REAL(rlon_end)
PRINT 1050, ncl
varexp=var(ncl+1)
DO ic=1,ncl
   varexp=varexp-var(ic)
END DO
PRINT 1060, 100._jprb*varexp/var(ncl+1)
PRINT 1070, (ic,ic=1,ncl)
PRINT 1080, (nxc(ic),ic=1,ncl)
PRINT 1090, (100._jprb*var(ic)/var(ncl+1),ic=1,ncl)
PRINT 1100, (SQRT(var(ic)/REAL(MAX(1,nxc(ic)))),ic=1,ncl)
DO ic=1,ncl
   PRINT 1110,ic,irc(ic)-1,(ixc(i,ic)-1,i=1,MIN(10,nxc(ic)))
   DO iline=2,1+(nxc(ic)-1)/10
      PRINT 1120, (ixc(i,ic)-1,i=1+(iline-1)*10,MIN(iline*10,nxc(ic)))
   END DO
END DO

PRINT 1130
DO ic=1,ncl
   ipippo=irc(ic)-1
   IF(ipippo <= 50) THEN
      ipippo=ipippo
      iens=1
   ELSE IF(ipippo > 50 .AND. ipippo <= 101) THEN
      ipippo=ipippo-51
      iens=2
   ELSE IF(ipippo > 101) THEN
      ipippo=ipippo-102
      iens=3
   END IF
!cccc         iens=irc(ic)/NEM+1
   PRINT 1140,ic,nxc(ic),irc(ic)-1-(iens-1)*nem,iyear(iens)  &
        ,imonth(iens),iday(iens),itime(iens),ilead(iens)
  
! added by Andrea Montani (17/7/2002) to have output file (fort.90)
  
   WRITE (90,'(a5,I2,a8,I3, a6,i3,1X,i4,i2.2,i2.2,1X,i2.2, a6,i2.2)')  &
        ' Cl. ',ic,' pop: ',nxc(ic), ' RM: ',ipippo,  &
        iyear(iens),imonth(iens),iday(iens),itime(iens), ' lag: ',ilead(iens)
  
! added by Andrea Montani (12/5/2005) to have another output file
! with all the cluster details (fort.95)
  
! the format 93(1x,I3) is needed because 93 is the maximum possible
! cluster population with 10 clusters (one cluster with 93 elements,
! the other 9 clusters with 1 element so as to have in total
! 102 elements)
  
   iiimax=nxc(ic)
   WRITE (95,'(a5,I2,a8,I3 ,a6,i3,1X,i4,i2.2,i2.2,1X,i2.2 ,a6,i2.2,a8,93(1X,i3))') &
         ' Cl. '  ,ic,' pop: ',nxc(ic),  &
         ' RM: '  ,ipippo ,iyear(iens),imonth(iens),iday(iens),itime(iens),  &
         ' lag: ',ilead(iens) ,' elem: ',(ixc(i,ic)-1,i=1,iiimax)
END DO



1000 FORMAT (/' Clustering method  ----->',2X,a17)
1010 FORMAT (' Selection mode  -------->',2X,a27)
1015 FORMAT (' Ensemble  -------------->',6X,i2)
1020 FORMAT (' Initial Date  ---------->',4X,i4,3(1X,i2),' UTC')
1030 FORMAT (' Forecast range (hours) ->',5X,i3,' - ',i3)
1040 FORMAT (' Area Limits (N/S/W/E) -->',4(3X,f5.1))
1050 FORMAT (' Number of clusters  ---->',5X,i3)
1060 FORMAT (' Explained Variance(%)  ->',3X,f5.1)
1070 FORMAT (' Cluster  --------------->',10(2X,i6))
1080 FORMAT (' Size  ------------------>',10(2X,i6))
1090 FORMAT (' Internal variance(%)  -->',10(3X,f5.1))
1100 FORMAT (' Radius ----------------->',10(1X,f7.1))
1110 FORMAT (/' CL ',i2,':',1X,'(',i3,')',10(1X,i3))
1120 FORMAT (13X,10(1X,i3))
1130 FORMAT (//7X,' Size   RM          Date Time     Lag'/)
1140 FORMAT (' CL ',i2,':',2X,i3,2X,i3,4X,i4,'/',i2.2,'/',i2.2, 3X,i2,6X,i2)


500 CONTINUE
STOP

!9100 WRITE(6,*)'ERROR: Forecast has a different grib length'
!STOP
END PROGRAM cluster
