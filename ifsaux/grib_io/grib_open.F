      SUBROUTINE GRIB_OPEN(kunit, cdfilnam, cdmode, 
     $                     kinfo, kinfo_len, kret)

      implicit none

c
c***  SUBROUTINE GRIB_OPEN(kunit, cdfilnam, cdmode, kinfo, kinfo_len, kret)
c
c     Sami Saarinen, ECMWF, 27/11/95
c
c***  Purpose:
c
c     To open GRIB file for read/write or append
c
c***  Externals:
c
c     PBOPEN      - Opens file (via pbio)
c     GRIB_STAT   - Gets GRIB-file length in bytes
c
c***  Notes:
c
c     Coded in Fortran-90
c
c***  Input variables
      character*(*), intent(in) :: cdfilnam ! Filename
      character*(*), intent(in) :: cdmode   ! Open mode: 'r'=read, 
                                            ! 'w'=write, 'a'=append
      integer, intent(in)  :: kinfo_len     ! Length of the info vector
c***  Output variables
      integer, intent(out) :: kunit         ! PBIO file pointer
      integer, intent(out) :: kret          ! Return code
                                            !  0 = OK
                                            ! -1 = Couldn't open file
                                            ! -2 = Invalid file name
                                            ! -3 = Invalid open mode
                                            ! -4 = Invalid GRIB-file
      integer, intent(out) :: 
     $     kinfo(kinfo_len)     ! Information vector (if mode='r')
                                ! (1) = GRIB-file length in bytes
                                ! (2) = GRIB-edition number
                                ! (3) = grid type (left justified key 'SH','GG' or 'LL')
                                ! (4) = 0=Regular, 1=Quasi-regular grid
                                ! (5) = # of vertical coordinates (0=surface fields)
                                !
                                ! For 'GG' and 'LL' :
                                ! (6) =   NDGL i.e. number of latitudes
                                ! (7) = 2*NDGL = NDLON i.e. number of longitudes
                                ! (8) = Not used
                                !
                                ! For 'SH' :
                                ! (6) = J pentagonal resolution parameter
                                ! (7) = K pentagonal resolution parameter
                                ! (8) = M pentagonal resolution parameter
                                !
                                ! (9) = Number of fields in GRIB-file (an estimate)
                                !(10) = Version number of the code table 2
                                !(11) = Date (YYMMDD)
                                !(12) = Time (HHMM)
                                !(13) = Latitude of the first grid point
                                !(14) = Longitude of the first grid point
                                !(15) = Latitude of the last grid point
                                !(16) = Longitude of the last grid point
                                !
                                ! The following three only where applicable:
                                !(17) = Direction increment i
                                !(18) = Direction increment j
                                !(19) = Number of latitudes between pole and equator
                                !(20) = MARS class parameter (ECMWF local): Values
                                !       1 = Operations ("od")
                                !       2 = Research ("rd")
                                !       3 = ECMWF re-analysis
                                !(21) = MARS type parameter (ECMWF local): Values
                                !       1 = First Guess ("fg")
                                !       2 = Analysis ("an")
                                !       3 = Initialized analysis ("ia")
                                !       4 = OI analysis
                                !       5 = 3D-var analysis
                                !       6 = 4D-var analysis
                                !       7 = 3D-var gradients
                                !       8 = 4D-var gradients
                                !       9 = Forecast ("fc")
                                !       etc.
                                !(22) = Experiment id ("axyz")
                                !(23..n) = Reserved for future use
                                ! n = 255:
                                ! n   = # of points along each parallel (quasi-regular)
                                !(n + 1 ... n + NDGL) = NLOEN(NDGL)
c-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      logical ll_open_read, ll_buffer_data, ll_file_exist
      integer j ,iret_pbio, i_ngriblen
      integer ifile_size, iedition, igrid_type, iregular
      integer ivert, ifields, iversion
      integer idate, itime
      integer ilat_start, ilon_start
      integer ilat_end, ilon_end
      integer idir_inc_i, idir_inc_j
      integer ihalf_parallels

#include "grib_internal.h"

      integer iword, idgl, idlon, ilen, i_penta(3)
      integer iclass, itype, iexpid
      character*2, save :: CL_spherical = 'SH'
      character*2, save :: CL_gaussian  = 'GG'
      character*2, save :: CL_latlon    = 'LL'
      character*2, save :: CL_not_supported = '  '

      integer, parameter :: i_info_inc = 255
      integer i_info(i_info_inc + jpni)

c-----------------------------------------------------------------------
c
c     1. Determine the open mode and open the file
c

      ll_open_read = (cdmode(1:1) == 'r' .or. cdmode(1:1) == 'R')

      if (ll_open_read .and. kinfo_len > 0)     kinfo(:) = 0

      if (ll_open_read) then
         inquire(file=cdfilnam, exist=ll_file_exist)
         if (.not. ll_file_exist) then
            kret = -1
            return
         endif
      endif

      call PBOPEN(kunit, cdfilnam, cdmode(1:1), iret_pbio)
      kret = iret_pbio

      if (len_trim(cdmode) > 1) then
         ll_buffer_data = (cdmode(2:2) == 'B')
         if (ll_buffer_data) then
            if (ll_open_read) then
               call UTIL_STAT(kunit, ifile_size)
               call UTIL_ALLOC_IOBUF(kunit, ifile_size, iret_pbio)
            else
               call UTIL_ALLOC_IOBUF(kunit, -1, iret_pbio)
            endif
            kret = iret_pbio
         endif
      else
         ll_buffer_data = .FALSE.
      endif

c-----------------------------------------------------------------------
c
c     2. Get some (advance) information to aid memory allocation etc.
c        ------------------------------------------------------------
c

      if (kret == 0 .and. ll_open_read .and. kinfo_len > 0) then

c
c     2.1 Get initial information from the very first GRIB-product
c

         call UTIL_STAT(kunit, ifile_size)
         i_info(1) = ifile_size

         inquire(iolength=nobytes) ngrib(1)
         i_ngriblen = size(ngrib) * nobytes

         call PBGRIB(kunit, ngrib, i_ngriblen, ilen, iret_pbio)

         call GRIBEX(nsec0, nsec1, 
     $        nsec2, rsec2,
     $        nsec3, rsec3,
     $        nsec4, 
     $        rsec4, size(rsec4),
     $        ngrib, i_ngriblen, 
     $        iword, 'I', iret_pbio)

c         call GRPRS0(nsec0)
c         call GRPRS1(nsec0,nsec1)
c         call GRPRS2(nsec0,nsec2,rsec2)

         iedition  = nsec0(2)
         i_info(2) = iedition

         idgl = 0
         idlon = 0

         ilat_start = 0
         ilon_start = 0
         ilat_end   = 0
         ilon_end   = 0
         idir_inc_i = 0
         idir_inc_j = 0
         ihalf_parallels = 0

         iregular  = nsec2(17)
         i_info(4) = iregular

         igrid_type = nsec2(1)
         if ( igrid_type == 50 .or.
     $        igrid_type == 60 .or.
     $        igrid_type == 70 .or.
     $        igrid_type == 80 ) then
            read(CL_spherical,'(a2)') igrid_type
            i_penta(1:3) = nsec2(2:4)
            i_info(6:8)  = i_penta(1:3)
         else if ( igrid_type ==  4 .or.
     $             igrid_type == 14 .or.
     $             igrid_type == 24 .or.
     $             igrid_type == 34 ) then
            read(CL_gaussian,'(a2)') igrid_type
            idgl      = nsec2(3)
            idlon     = 2*idgl
            i_info(6) = idgl
            i_info(7) = idlon
            i_info(8) = 0
            ilat_start = nsec2(4)
            ilon_start = nsec2(5)
            ilat_end   = nsec2(7)
            ilon_end   = nsec2(8)
            if (nsec2(6) == 128) idir_inc_i = nsec2(9)
            ihalf_parallels = nsec2(10)
         else if ( igrid_type ==  0 .or.
     $             igrid_type == 10 .or.
     $             igrid_type == 20 .or.
     $             igrid_type == 30 ) then
            read(CL_latlon,'(a2)') igrid_type
            idgl      = nsec2(3)
            idlon     = 2*idgl
            i_info(6) = idgl
            i_info(7) = idlon
            i_info(8) = 0
            ilat_start = nsec2(4)
            ilon_start = nsec2(5)
            ilat_end   = nsec2(7)
            ilon_end   = nsec2(8)
            if (nsec2(6) == 128) then
               idir_inc_i = nsec2(9)
               idir_inc_j = nsec2(10)
            endif
         else
            read(CL_not_supported,'(a2)') igrid_type
            i_info(6) = 0
            i_info(7) = 0
            i_info(8) = 0
         endif
         i_info(3)  = igrid_type
         i_info(13) = ilat_start
         i_info(14) = ilon_start
         i_info(15) = ilat_end
         i_info(16) = ilon_end
         i_info(17) = idir_inc_i
         i_info(18) = idir_inc_j
         i_info(19) = ihalf_parallels

         ivert     = nsec2(12)
         i_info(5) = ivert

         if (nsec0(1) > 0) then
            ifields = ifile_size / nsec0(1)
         else
            ifields = 0
         endif
         i_info(9) = ifields

         iversion   = nsec1(1)
         i_info(10) = iversion

         if (iregular == 0) then
            do j=1,idgl
               i_info(i_info_inc + j) = idlon
            enddo
         else
            do j=1,idgl
               i_info(i_info_inc + j) = nsec2(22 + j)
            enddo
         endif

         idate = nsec1(10)*10000 + nsec1(11)*100 + nsec1(12)
         itime = nsec1(13)*100 + nsec1(14)

         i_info(11) = idate
         i_info(12) = itime

         iclass = nsec1(38)
         itype  = nsec1(39)
         iexpid = nsec1(41)

         i_info(20) = iclass
         i_info(21) = itype
         i_info(22) = iexpid

         do j=1,min(size(i_info),kinfo_len)
            kinfo(j) = i_info(j)
         enddo

         call GRIB_REWIND(kunit, iret_pbio)
      endif

      return
      END

