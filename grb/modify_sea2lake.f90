SUBROUTINE modify_sea2lake(nreadkey,geo,readkey,allfld)

 !
 ! Swap lake and sea fractions
 !
 ! Ulf Andrae, SMHI, 2016
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key_name
 USE interpol,         ONLY : lat,lon, clear_interpol,setup_interpol

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 TYPE(geometry),     INTENT(IN   ) :: geo
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k,n,psea,plake, &
                       is,ie,js,je

 REAL(KIND=jprb) :: sea(geo%nlon,geo%nlat), &
                   lake(geo%nlon,geo%nlat)

 REAL(KIND=jprb), ALLOCATABLE :: poly(:,:)

 LOGICAL :: mask(geo%nlon,geo%nlat)
 TYPE(grib_api_key)  :: key

 CHARACTER(LEN=20),DIMENSION(2) :: lakes
 lakes(1) = 'vanern.dat'
 lakes(2) = 'vattern.dat'


 CALL clear_interpol
 CALL setup_interpol(geo,geo)

 mask = .FALSE.

 DO k=1,SIZE(lakes)

   WRITE(6,'(2A)')' Read:',lakes(k)

   OPEN(UNIT=115,FILE=lakes(k))
   READ(115,*)n
   ALLOCATE(poly(2,n))
   DO i=1,n
     READ(115,*)poly(:,i)
   ENDDO

   DO j=1,geo%nlat
    DO i=1,geo%nlon
      mask(i,j) = (mask(i,j) .OR. &
       insidep(lon(i,j),lat(i,j),poly(2,:),poly(1,:),n) )
    ENDDO
   ENDDO

 DEALLOCATE(poly)

 ENDDO


 key%faname = 'FRAC_SEA'
 CALL soft_check_key_name(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
   key%faname = 'SFX.'//TRIM(key%faname)
   CALL soft_check_key_name(key,readkey,nreadkey,.TRUE.)
 ENDIF
 psea = key%pos

 key%faname = 'FRAC_WATER'
 CALL soft_check_key_name(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
   key%faname = 'SFX.'//TRIM(key%faname)
   CALL soft_check_key_name(key,readkey,nreadkey,.TRUE.)
 ENDIF
 plake = key%pos

 lake = allfld(:,:,plake)
 sea = allfld(:,:,psea)
 
 WHERE(mask .AND. ( lake >= 0.999_jprb ) ) mask = .TRUE.

 WHERE(mask)
   allfld(:,:,plake) = sea
   allfld(:,:,psea) = lake
 ENDWHERE

 ! Check if we have missed any points

 n=0
 DO k=1,1
  DO j=1,geo%nlat
   DO i=1,geo%nlon

    IF ( mask(i,j) ) CYCLE

    is=MAX(1,i-1)
    ie=MIN(geo%nlon,i+1)
    js=MAX(1,j-1)
    je=MIN(geo%nlat,j+1)

    ! No surrounding points inside the mask
    IF ( .NOT. ANY(mask(is:ie,js:je)) ) CYCLE

    ! Update if we have big enough fraction
    IF ( lake(i,j) >= 0.1_jprb ) THEN
      n=n+1
      allfld(i,j,plake) = sea(i,j)
      allfld(i,j,psea)  = lake(i,j)
    ENDIF
       
   ENDDO
  ENDDO
 ENDDO

CONTAINS
! -----------------------------------------------
! -----------------------------------------------
! -----------------------------------------------
      Function Insidep(a,b,x,y,n)
!     This function returns a value of true if the point
!     a,b lies within the polygon defined by vertices
!     x(n),y(n) and a value of false othervise. The
!     first and last elements of the vectors x and y
!     must be identical (x(1)=x(n), y(1)=y(n)).
!
!     The boundary is excluded from the polygon
!
!     Author: Carl Fortelius
!     Date:   13. JAN. 1997
!

      use glkind, only : jprb
      implicit none
      integer n,i,nle,nge
      real(kind=jprb) a, b, x(n), y(n), yc
      Logical insidep

      insidep=.false.

      nle=0
      nge=0
      Do i=2,n
      If ( (x(i-1).le.a) .neqv. (x(i).le.a)) then
        yc = y(i-1) + (y(i)-y(i-1))/(x(i)-x(i-1))*(a-x(i-1))
        if(yc.le. b) nle=nle+1
        if(yc.ge. b) nge=nge+1
      End if
      End do

      insidep = (mod(nle,2).ne.0) .and.(mod(nge,2).ne.0)

      End Function Insidep

END SUBROUTINE modify_sea2lake
