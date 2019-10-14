SUBROUTINE create_averaged_values(myproc, kobs_averaged)
<<<<<<< HEAD:src/odb/cma2odb/create_averaged_values.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/create_averaged_values.F90
USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
USE odb_module
USE mpl_module
USE odbutil, ONLY : ODB_tdiff

implicit none

#include "getactivedb.func.h"

INTEGER(KIND=JPIM), intent(in)  :: myproc
INTEGER(KIND=JPIM), intent(in)  :: kobs_averaged
!*AF hard-coded; we should use ODB_getvarindex...
INTEGER(kind=jpim), parameter   :: ii_nobs_averaged=7, ii_date=11, ii_time = 4, ii_scanpos = 5, ii_obsvalue = 10, ii_channel = 9
INTEGER(kind=jpim), parameter   :: ii_lat=16, ii_lon = 17, ii_azimuth = 29, ii_zenith = 28
INTEGER(kind=jpim), parameter   :: ii_stdev_averaged=8, ii_channel_qc = 34

type mask_type
   integer(kind=jpim)           :: size_mask
   integer(kind=jpim)           :: center_x, center_y
   INTEGER(kind=jpim), pointer  :: mask_values(:,:)
end type mask_type

type list_columns
  real(kind=jprd) :: obsvalue
  real(kind=jprd) :: lat
  real(kind=jprd) :: lon
  integer(kind=jpim) :: time
  real(kind=jprd) :: zenith
  real(kind=jprd) :: azimuth
  real(kind=jprd) :: scanpos
  integer(kind=jpim) :: channel_qc
  logical         :: done
end type list_columns

! ODB missing values
integer(kind=jpim), parameter   :: RMDI = -2147483647
integer(kind=jpim), parameter   :: NMDI = 2147483647

INTEGER(KIND=JPIM)              :: nb_channels, nb_scanpos, nb_satid, nrows, nb_time
INTEGER(KIND=JPIM)              :: errflg
character(len=256)              :: mask_filename, tmp
character(len=10)               :: mask_size
INTEGER(KIND=JPIM)              :: rc, nproc, pid
INTEGER(KIND=JPIM)              :: npools
INTEGER(KIND=JPIM)              :: j, jpool, isatid, ichannel, nmypools, ipoolno, jr, jf
INTEGER(KIND=JPIM)              :: ncols, nra
INTEGER(KIND=JPIM)              :: nb_maxvalues
REAL(kind=JPRD)                 :: oldvalue, current_satid
INTEGER(KIND=JPIM)              :: h   ! ODB handle
INTEGER(KIND=JPIM)              :: info(2)
integer(kind=jpim)              :: isopendb
integer(kind=jpim)              :: ios
integer(kind=jpim)              :: pred_date, pred_time, pred_scanpos, j_time
INTEGER(KIND=JPIM), allocatable :: mypools(:)

REAL(kind=JPRD), ALLOCATABLE    :: max_values(:,:) ! to get max(scanpos) and max(vertco_reference_1) i.e. channels
REAL(kind=JPRD), ALLOCATABLE    :: satid(:,:)      ! contains satellite identifier per pool
INTEGER(kind=JPIM), ALLOCATABLE :: averaging_method(:)     ! contains the list of averaging method to be used per channels
! 0 no averaging
! 1 simple mean
LOGICAL                         :: mask_file_closed
REAL(kind=JPRD), ALLOCATABLE    :: x(:,:)          
REAL(KIND=JPRD)                 :: ref_tdiff       ! expected time difference between two scanlines (8 s for AMSUA)
REAL(KIND=JPRD)                 :: tdiff           ! time difference between two rows
INTEGER(KIND=JPIM)              :: incr_diff       ! time increment for j_time
INTEGER(KIND=JPIM)              :: incr_diff2      ! time increment for j_time : after gap remapping
INTEGER(KIND=JPIM)              :: ich, iavg

TYPE(mask_type)                 :: mask

type(list_columns), ALLOCATABLE    :: reshaped_values(:,:)
integer(kind=jpim), allocatable :: index_row(:,:)


REAL(KIND=JPRD)                 :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('CREATE_AVERAGED_VALUES',0,ZHOOK_HANDLE)

! lazy: Each MPI task reads the mask file.... 

write(mask_size,'(I10)') kobs_averaged
mask_size=adjustl(mask_size)
mask_filename='mask'//trim(mask_size)//'x'//trim(mask_size)//'.txt'

mask_file_closed=.true.
OPEN( UNIT=1,             &
      FILE=trim(mask_filename),   &
      FORM="formatted",    &
      ACCESS="sequential", &
      ACTION="read",       &
      POSITION="rewind",   &
      IOSTAT=ios )
if ( ios /= 0 ) call mpl_abort( "problem to open mask file "// trim(mask_filename))
mask_file_closed=.false.
mask%size_mask=0
READ( UNIT=1, fmt=* ) ref_tdiff
READ( UNIT=1, fmt=* ) mask%center_x, mask%center_y
READ( UNIT=1, fmt=* ) mask%size_mask
if (mask%size_mask>0) then
  allocate(mask%mask_values(mask%size_mask,mask%size_mask))
  read(unit=1, fmt=*) mask%mask_values
else 
  call mpl_abort( "problem size_mask is not greater than 0!!!")
end if

h=getactivedb()

nmypools = ODB_poolinfo(h)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(h, mypools)

do jpool=1,nmypools
  ipoolno = mypools(jpool)

  rc = ODB_select(h,'max_values',nb_maxvalues,ncols,nra=nra,poolno=ipoolno)
  if (nb_maxvalues <= 0) cycle ! if not it means the pool is empty; we do not need to process it
  ALLOCATE(max_values(nra,0:ncols))
  rc = ODB_get(h,'max_values',max_values,nb_maxvalues,ncols,poolno=ipoolno)
! col = 1 is max(scanpos)
  nb_scanpos = max_values(1,1)
! col = 2 is max(vertco_reference_1)
  nb_channels = max_values(1,2)
  rc = ODB_cancel(h,'max_values',poolno=ipoolno)
  deallocate(max_values)
  if (nb_channels == 0) cycle  ! this pool does not have data
  if (.not. mask_file_closed) then
! Not thread-safe...
    if (myproc == 1) then
      write(0,*) 'nb_scanpos = ', nb_scanpos, ' nb_channels = ', nb_channels
    endif
    ! We can read the averaging method per channel
    if (allocated(averaging_method)) deallocate(averaging_method)
    allocate(averaging_method(nb_channels))
    averaging_method(:) = 0 ! no averaging per default
    READ( UNIT=1, fmt=*, IOSTAT=ios) tmp
    do while (ios == 0) 
      READ( UNIT=1, fmt=* , IOSTAT= ios) ich, iavg
      if (ios == 0 .and. ich>0 .and. ich <= nb_channels) then
        averaging_method(ich) = iavg
        write(0,*) 'Averaging method channel = ', ich, ' = ', iavg
      endif
    enddo
    mask_file_closed=.true.
  endif
     
  rc = ODB_select(h,'satellite_identifier_list',nb_satid,ncols,nra=nra,poolno=ipoolno)
  if (myproc == 1) write(0,*) 'nb_satid = ', nb_satid
  if (nb_satid > 0) then
    ALLOCATE(satid(nra,0:ncols))
    rc = ODB_get(h,'satellite_identifier_list',satid,nb_satid,ncols,poolno=ipoolno)
    rc = ODB_cancel(h,'satellite_identifier_list',poolno=ipoolno)
    do isatid = 1, nb_satid
      current_satid = satid(isatid,1) ! careful index 1 is hard-coded...
      if (myproc == 1) write(0,*) 'current_satid = ', current_satid
      oldvalue = ODB_setval(h,'$satellite_identifier',current_satid, viewname='count_scanpos')
      rc = ODB_select(h,'count_scanpos',nb_time,ncols,nra=nra,poolno=ipoolno)
      rc = ODB_getsize(h, 'count_scanpos', nb_time, ncols,poolno=ipoolno)
      rc = ODB_cancel(h,'count_scanpos',poolno=ipoolno)

      nb_time = nb_time*(mask%size_mask+1)  ! Caters for worst case: one time per scan, gap after each scan-line
      ! AF: write(0,*) 'nb_time = ', nb_time
      allocate(reshaped_values(nb_time, nb_scanpos))
      allocate(index_row(nb_time, nb_scanpos))

      do ichannel = 1, nb_channels
        reshaped_values(:,:)%obsvalue = RMDI
        reshaped_values(:,:)%lat = RMDI
        reshaped_values(:,:)%lon = RMDI
        reshaped_values(:,:)%time = NMDI
        reshaped_values(:,:)%azimuth = RMDI
        reshaped_values(:,:)%zenith = RMDI
        reshaped_values(:,:)%scanpos = NMDI
        reshaped_values(:,:)%channel_qc = NMDI
        reshaped_values(:,:)%done = .false.
        index_row(:,:) = -1

        oldvalue = ODB_setval(h,'$satellite_identifier',current_satid, viewname='radiance_averaging')
        oldvalue = ODB_setval(h,'$channel',ichannel, viewname='radiance_averaging')

        rc = ODB_select(h,'radiance_averaging',nrows,ncols,nra=nra,poolno=ipoolno)

        ! AF: write(0,*) 'nrows = ', nrows, nra
        if (nrows > 0) then
          ALLOCATE(x(nra,0:ncols))
          rc = ODB_get(h,'radiance_averaging',x,nrows,ncols,poolno=ipoolno)

          pred_date = x(1, ii_date)
          pred_time = x(1, ii_time)
          pred_scanpos=x(1, ii_scanpos)

          j_time = 1
          do jr=1, nrows
            tdiff = abs(ODB_tdiff(int(x(jr,ii_date)),int(x(jr, ii_time)),int(pred_date), int(pred_time)))
            if (int(x(jr, ii_scanpos) - pred_scanpos) < 0 &
             &  .or. tdiff > ref_tdiff)  then
              tdiff = abs(ODB_tdiff(int(x(jr,ii_date)),int(x(jr, ii_time)),int(pred_date), int(pred_time)))
              pred_time = x(jr, ii_time)
              pred_date = x(jr, ii_date)
              incr_diff = nint(tdiff/ref_tdiff)
              ! if (incr_diff <=0) incr_diff=1
              ! j_time = j_time + min(incr_diff,2) ! Reshape to a gap of one scanline even if gap is larger
              ! if (incr_diff > 1) write(0,*) 'incr_diff ', incr_diff,  x(jr, 1), current_satid
              ! Reshape to a gap of 0 to mask%size_mask in order to align the
              ! array on mask%size_mask boundaries
              ! Also create a gap if incr_diff /= 1. This may occurs because of
              ! multiple gen_centre/gen_subcentre.
              if (incr_diff /= 1) then
                if (MOD(j_time,mask%size_mask) == 0) then
                  incr_diff2 = 1
                else
                  incr_diff2 = mask%size_mask * ( j_time / mask%size_mask + 1) + 1 - j_time
                endif
                j_time = j_time + incr_diff2
                ! AF:
                !write(0,'(A,I12,A,I2,A,I12,A,F12.1,F6.1)') 'incr_diff ', incr_diff, ' reshaped to ', incr_diff2, &
                !  & ' now j_time=', j_time, ' (seqno, satid)=', x(jr, 1), current_satid
              else
                j_time = j_time + 1
              endif
            endif
            pred_scanpos=x(jr, ii_scanpos)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%obsvalue = x(jr, ii_obsvalue)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%lat = x(jr, ii_lat)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%lon = x(jr, ii_lon)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%azimuth = x(jr, ii_azimuth)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%zenith = x(jr, ii_zenith)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%scanpos = x(jr, ii_scanpos)
            reshaped_values(j_time, int(x(jr, ii_scanpos)))%time = int(x(jr, ii_time))
            reshaped_values(j_time,int( x(jr, ii_scanpos)))%channel_qc = int(x(jr, ii_channel_qc))
            if (reshaped_values(j_time, int(x(jr, ii_scanpos)))%done) then
            jf=index_row(j_time, int(x(jr, ii_scanpos)))
            ! AF: write(0,*) 'Error done already! ',  x(jr, 1), x(jf, 1), jr, x(jr, ii_scanpos), current_satid, &
            !  & x(jr,ii_date), x(jr, ii_time), x(jr,11), &
            !jf, x(jf, ii_scanpos), x(jf,ii_date), x(jf, ii_time), x(jf, 11), & 
            !tdiff, ref_tdiff, pred_date, pred_time
          endif
          reshaped_values(j_time, int(x(jr, ii_scanpos)))%done = .true.
          index_row(j_time, int(x(jr, ii_scanpos))) = jr
        enddo

        call add_averaged_values(h, mask, reshaped_values, index_row, averaging_method(ichannel), &
                                 nb_time, nb_scanpos, ipoolno, kobs_averaged)


        rc = ODB_put(h,'radiance_averaging',x,nrows,ncols,poolno=ipoolno)
        rc = ODB_cancel(h,'radiance_averaging',poolno=ipoolno)
        deallocate(x)

      end if ! nrows > 0
      enddo
      deallocate(reshaped_values)
      deallocate(index_row)

    end do ! isatid 

    deallocate(satid)
  end if ! nb_satid > 0
end do ! jpool

if (associated(mask%mask_values)) deallocate(mask%mask_values)
if (allocated(averaging_method)) deallocate(averaging_method)
if (allocated(mypools)) deallocate(mypools)

close(unit=1)

IF (LHOOK) CALL DR_HOOK('CREATE_AVERAGED_VALUES',1,ZHOOK_HANDLE)

contains 
  !==================================================================================
  subroutine add_averaged_values(h, m, y, idx, kavg_method, ktime, kscanpos, kpool, kobs_averaged)
    implicit none
    integer(kind=jpim), intent(in)                :: h
    integer(kind=jpim), intent(in)                :: kpool, ktime, kscanpos, kobs_averaged
    TYPE(mask_type), intent(in)                   :: m
    type(list_columns), intent(inout)             :: y(:,:)
    integer(kind=jpim), intent(in)                :: idx(:,:)
    integer(kind=jpim), intent(in)                :: kavg_method
    
    integer(kind=jpim)                            :: jp, jr, js, jss, jpp
    INTEGER(kind=jpim)                            :: nb_elem
    INTEGER(kind=jpim)                            :: newchannel_qc
    REAL(kind=JPRD)                               :: newvalue, newvalue2, newlat, newlon
    REAL(kind=JPRD)                               :: newlats(kobs_averaged*kobs_averaged)
    REAL(kind=JPRD)                               :: newlons(kobs_averaged*kobs_averaged)
    REAL(kind=JPRD)                               :: newazimuth, newzenith, newscanpos
    REAL(kind=JPRD)                               :: variance

    ! AF: write(0,*) 'KTIME= ', ktime, m%size_mask, ' KSCANPOS = ', kscanpos
    do js=1, ktime, m%size_mask
      do jp=1, kscanpos, m%size_mask
        nb_elem = 0
        newvalue = 0.0_JPRD
        newvalue2 = 0.0_JPRD
        newlat = 0.0_JPRD
        newlon = 0.0_JPRD
        newlats = 0.0_JPRD
        newlons = 0.0_JPRD
        newazimuth = 0.0_JPRD
        newzenith = 0.0_JPRD
        newscanpos = 0
        newchannel_qc = 0
        do jss=0, m%size_mask-1
          do jpp=0, m%size_mask-1
            if ((js + jss) <=  ktime .and. &
                (jp + jpp) <=  kscanpos ) then
              ! Need to check for valid values on a header-entry here (check for incomplete
              ! samples)
              if (      y(js + jss, jp + jpp)%lat /= RMDI &
               &  .and. y(js + jss, jp + jpp)%lon /= RMDI &
               &  .and. m%mask_values(jss+1,jpp+1) .eq. 1) then
                if (kavg_method == 1) then ! we compute the average for obsvalue 
                  if (newvalue /= RMDI .and. y(js + jss, jp + jpp)%obsvalue /= RMDI) then
                    newvalue = newvalue + y(js + jss, jp + jpp)%obsvalue
                    newvalue2 = newvalue2 + y(js + jss, jp + jpp)%obsvalue**2
                  else
                    newvalue = RMDI
                    newvalue2 = RMDI
                  endif
                  newchannel_qc = IOR(newchannel_qc, y(js + jss, jp + jpp)%channel_qc)
                else ! only two methods for now
                     ! always take the center value
                  if(js + m%center_y-1 < ktime .and. jp + m%center_x-1 < kscanpos)then
                    if (newvalue /= RMDI .and. y(js + m%center_y-1 , jp + m%center_x-1)%obsvalue /= RMDI) then
                      newvalue = newvalue + y(js + m%center_y-1 , jp + m%center_x-1)%obsvalue
                      newvalue2 = newvalue2 + y(js + m%center_y-1, jp + m%center_x-1)%obsvalue**2
                    else
                      newvalue = RMDI
                      newvalue2 = RMDI
                    endif
                    newchannel_qc = IOR(newchannel_qc, y(js + m%center_y-1, jp + m%center_x-1)%channel_qc)
                  endif
                endif
                newlats(nb_elem + 1) = y(js + jss, jp + jpp)%lat
                newlons(nb_elem + 1) = y(js + jss, jp + jpp)%lon
                if ( newazimuth /= RMDI .and. y(js + jss, jp + jpp)%azimuth /= RMDI ) then
                   newazimuth = newazimuth + y(js + jss, jp + jpp)%azimuth
                else
                   newazimuth = RMDI
                endif
                if ( newzenith /= RMDI .and. y(js + jss, jp + jpp)%zenith /= RMDI ) then
                   newzenith = newzenith + y(js + jss, jp + jpp)%zenith
                else
                   newzenith = RMDI
                endif
                newscanpos = newscanpos + y(js + jss, jp + jpp)%scanpos
                nb_elem = nb_elem + 1
              endif
            endif
          enddo
        enddo
        
        ! Finalise averaging for valid samples
        if (nb_elem  == sum(m%mask_values) )  then
          if ( newvalue /= RMDI ) then
            x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_obsvalue) = newvalue / nb_elem
            if (nb_elem > 1) then
              variance = nb_elem/(nb_elem-1)*(newvalue2/nb_elem - & 
               &          x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_obsvalue)**2)
              x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_stdev_averaged) &
               &                 = sqrt(max(0.0_JPRD,variance))
            else
              x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_stdev_averaged) = 0.0_JPRD
            endif
          else
            x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_obsvalue) = RMDI
            x(index_row(js+m%center_y-1, jp+m%center_x-1), ii_stdev_averaged) = RMDI
          endif
          x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_channel_qc) = newchannel_qc
          call average_latlon(newlats,newlons, nb_elem, newlat, newlon)
          x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_lat) = newlat
          x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_lon) = newlon 

          if ( newazimuth /= RMDI ) then
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_azimuth) = newazimuth / nb_elem
          else
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_azimuth) = RMDI
          endif

          if (newzenith /= RMDI ) then
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_zenith) = newzenith / nb_elem
          else
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_zenith) = RMDI
          endif
          x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_scanpos) = int(newscanpos / nb_elem)
          if (kavg_method == 1) then ! we compute the average for obsvalue
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_nobs_averaged) = nb_elem
          else
            x(index_row(js+m%center_y-1, jp+m%center_x-1 ), ii_nobs_averaged) = 1
          end if
        end if
      enddo
    enddo


  end subroutine add_averaged_values

  !==================================================================================
subroutine average_latlon(lats,lons, ntotal_size, avlat, avlon)

USE YOMCT0,   ONLY : LECMWF

Implicit none

real(kind=jprd), dimension(ntotal_size), intent(in) :: lats ! Input latitudes
real(kind=jprd), dimension(ntotal_size), intent(in) :: lons ! Input longitude
Real(kind=jprd), intent(out)              :: avlat,avlon    ! Average latitude/longitude

Real(kind=jprd)                           :: zpi
Real(kind=jprd)                           :: zdeg2rad

Integer(kind=jpim), intent(in)            :: ntotal_size 
real(kind=jprd), dimension(ntotal_size)   :: radlats          ! Input latitudes (radians)
real(kind=jprd), dimension(ntotal_size)   :: radlons          ! Input longitude (radians)

Real(kind=jprd)                           :: xs(ntotal_size)     ! Cartesian coordinates of lat/lon
Real(kind=jprd)                           :: ys(ntotal_size)
Real(kind=jprd)                           :: zs(ntotal_size)

Real(kind=jprd)                           :: x,y,z            ! Mean cartesian coordinates
Real(kind=jprd)                           :: norm             ! Norm of mean cartesian coordinates

!===============================

zpi = 2.0_jprd * asin(1.0_jprd)
zdeg2rad = zpi / 180.0_jprd

! Degrees to Radians conversion (if needed)
if (LECMWF) then
  radlons = lons * zdeg2rad
  radlats = lats * zdeg2rad
else
  radlons = lons
  radlats = lats
endif

! Convert to Cartesian coordinates

xs = Cos(radlons)*Cos(radlats)
ys = Sin(radlons)*Cos(radlats)
zs = Sin(radlats)

! Average in Cartesian coordinates

x = Sum(xs)/ntotal_size
y = Sum(ys)/ntotal_size
z = Sum(zs)/ntotal_size

! Normalise

norm = Sqrt(x**2 + y**2 + z**2)

x = x/norm
y = y/norm
z = z/norm

! Convert to latitude/longitude

avlat = Asin(Min(1.0_jprd,Max(-1.0_jprd,z)))

If(z == 1.0_jprd)Then
  avlon = 0.0_jprd
Else
  if (x == 0) Then
    if (y > 0) Then
      avlon = zpi / 2
    else
      avlon = -zpi / 2
    endif
  else
    avlon=atan2(y,x)
  endif
EndIf

! If(Cos(avlat) == 0.0_jprd)Then
  ! avlon = 0.0_jprd
! Else
  ! If( x / Cos(avlat) >= 0.0_jprd )Then
    ! avlon = Asin(Min(1.0_jprd,Max(-1.0_jprd,y / Cos(avlat))))
  ! Else
    ! avlon = pi - Asin(Min(1.0_jprd,Max(-1.0_jprd,y / Cos(avlat))))
  ! EndIf
! EndIf
! If(avlon > pi) avlon = avlon - 2 * pi

if (LECMWF) then
  avlat = avlat / zdeg2rad
  avlon = avlon / zdeg2rad
endif

End Subroutine average_latlon

#include "openmp_obs_undef.h"

end SUBROUTINE create_averaged_values
