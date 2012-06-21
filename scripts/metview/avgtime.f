C
C reads GRIB data and determines temporal average
C
C Compile: pgf90 -O2 -o avgtime avgtime.f -lmars -lemos (Linux)
C          xlf90 -O3 -o avgtime avgtime.f -lmars $EMOSLIB -qfixed (IBMs)
C
      integer*4 ISEC0(2), ISEC1(1024), ISEC2(1024), ISEC3(2)
      integer*4 ISEC4(1024)
      integer*4, allocatable :: IFIELD(:)

      real*8 dlon, dlat, dpara, dlev, dtime     ! communication with METVIEW

      real ZSEC2(512), ZSEC3(2)
      real, allocatable :: ZSEC4(:), ZSEC4A(:), AVG(:,:,:)
      real, allocatable :: LEVELS(:), PARAM(:) 
      integer, allocatable :: LENGTH(:)

      character*50 filename

C --- infos
C      write(*,*)'--I message from avgtime()'

C --- Get first argument for an input fieldset. ICNT is the number of fields.
      call MGETG (IGRIB1,ICNT)

C --- Get field dimensions as further arguments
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

C --- field size
      ISIZE = nlon*nlat
      
C --- allocate some memory
      allocate(IFIELD(ISIZE),stat=ierr)
       if (ierr.ne.0) stop '--E to allocate memory'
      allocate(ZSEC4(ISIZE),ZSEC4A(ISIZE),stat=ierr)
       if (ierr.ne.0) stop '--E to allocate memory'
      allocate(AVG(ISIZE,nlev,npara),stat=ierr)
       if (ierr.ne.0) stop '--E to allocate memory'
      allocate(levels(nlev),param(npara),stat=ierr)
       if (ierr.ne.0) stop '--E to allocate memory'
      allocate(length(npara),stat=ierr)
       if (ierr.ne.0) stop '--E to allocate memory'

C --- init
      IFIELD = 0
      ZSEC4 = 0.0
      ZSEC4A = 0.0
      AVG = 0.0

      do i = 1, ntime
        do j = 1, nlev
          do k = 1, npara

            call MLOADG (IGRIB1,IFIELD,ISIZE)

            call GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4, 
     &                   ZSEC4,ISIZE,IFIELD,ISIZE,IWORD,'D',IERR) 

            IF (ierr .ne. 0) THEN
              write(*,*)'--E ERROR in call to GRIBEX()!'
              write(*,*)'--E AVGTIME() STOPPED!'
              STOP
            ENDIF

            param(k) = isec1(6)
            length(k) = isec4(2)
            levels(j) = isec1(8)

            do l = 1, nlon*nlat
              avg(l,j,k) = avg(l,j,k) + ZSEC4(l)/float(ntime)
            enddo

          enddo ! end of loop over parameters
        enddo   ! end of loop over levels
      enddo     ! end of loop over time

C --- Create a new output fieldset
      call MNEWG (IGRIB2)

      do j = 1, nlev
        do k = 1, npara

          do l = 1, nlon*nlat
            ZSEC4(l) = avg(l,j,k)
          enddo

          isec1(6) = param(k)
          isec4(2) = length(k)
          isec1(8) = levels(j)

          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4, 
     &                 ZSEC4,ISIZE,IFIELD,ISIZE,IWORD,'C',IERR)

          CALL MSAVEG (IGRIB2,IFIELD,IWORD)

        enddo ! end of loop over parameters
      enddo   ! end of loop over levels

      CALL MSETG (IGRIB2)

      end
