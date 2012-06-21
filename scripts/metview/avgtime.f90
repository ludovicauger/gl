extern avgtime(p1:fieldset,p2:number,p3:number,p4:number,p5:number,p6:number) "fortran90" inline

      Program Main
      use grib_api
!
! reads GRIB data and determines temporal average
! converted to GRIB_API by Iain Russels
!
! Compile: f90 -o avgtime avgtime.f90 -lmars -lemos
!
      integer, allocatable :: IFIELD(:)
      integer :: igrib_in, igrib_out                         ! grib_api 'handles'
      integer :: iret                                        ! grib_api return code
      integer(kind=kindOfSize) :: byte_size                  ! size of grib message for grib_api
      character(len=1), dimension(:), allocatable :: message ! grib message container

      real*8 dlon, dlat, dpara, dlev, dtime     ! communication with METVIEW

      real, allocatable :: values(:), AVG(:,:,:)
      real, allocatable :: LEVELS(:), PARAM(:)

      character*50 filename

! --- infos
!      write(*,*)'I message from avgtime()'

! --- Get first argument for an input fieldset. ICNT is the number of fields.
      call MGETG (IGRIB1,ICNT)

! --- Get field dimensions as further arguments
      call MGETN2 (DLON)
      nlon = int(dlon)

      call MGETN2 (DLAT)
      nlat = int(dlat)

      call MGETN2 (DPARA)
      npara = int(dpara)

      call MGETN2 (DLEV)
      nlev = int(dlev)

      call MGETN2 (DTIME)
      ntime = int(dtime)

! --- field size
      ISIZE = nlon*nlat
      IPNTS = ISIZE
      
! --- allocate some memory
      allocate(IFIELD(ISIZE + 10000),stat=ierr)    ! +10k for grib header
       if (ierr.ne.0) stop 'E to allocate memory'
      allocate(values(IPNTS),stat=ierr)
       if (ierr.ne.0) stop 'E to allocate memory'
      allocate(AVG(IPNTS,nlev,npara),stat=ierr)
       if (ierr.ne.0) stop 'E to allocate memory'
      allocate(levels(nlev),param(npara),stat=ierr)
       if (ierr.ne.0) stop 'E to allocate memory'

! --- init
      values = 0.0
      AVG = 0.0

      do i = 1, ntime
        do j = 1, nlev
          do k = 1, npara

            call MLOADG (IGRIB1,IFIELD,ISIZE)
!            //printf ("x: %f, DBL: %f , ", x, DBL_MAX);

! ---       transfer the integer grib message into a character array for grib_api
            length = size(transfer(IFIELD, message))
            allocate(message(length))
            message = transfer(IFIELD, message)

            call grib_new_from_message(igrib_in, message)  ! get a grib_api handle


! ---       get the array of values, plus some grib parameteters
            call grib_get_real8_array (igrib_in, 'values', values, iret)
            call grib_get (igrib_in, 'indicatorOfParameter', param(k))
            call grib_get (igrib_in, 'level',                levels(j))


! ---       perform the averaging
            do l = 1, nlon*nlat
              avg(l,j,k) = avg(l,j,k) + values(l)/real(ntime)
            enddo

          enddo ! end of loop over parameters
        enddo   ! end of loop over levels
      enddo     ! end of loop over time


! --- Create a new output fieldset
      call MNEWG (IGRIB2)

      do j = 1, nlev
        do k = 1, npara

          do l = 1, nlon*nlat
            values(l) = avg(l,j,k)
          enddo

! ---     create a new output grib with this data
          call grib_get_message_size(igrib_in, byte_size)
          allocate(message(byte_size), stat=ierr)
          call grib_copy_message(igrib_in, message)
          call grib_new_from_message(igrib_out, message)

! ---     set the values array and other parameters
          call grib_set(igrib_out, 'indicatorOfParameter', param(k))
          call grib_set(igrib_out, 'level', levels(j))
          call grib_set_real8_array (igrib_out, 'values', values, iret)
          call grib_copy_message(igrib_out, message)


! ---     pass the grib message back to Metview
          CALL MSAVEG (IGRIB2,message,byte_size/4)

        enddo ! end of loop over parameters
      enddo   ! end of loop over levels

      CALL MSETG (IGRIB2)

      end

end inline
