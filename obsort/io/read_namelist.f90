      SUBROUTINE read_namelist(log_io, nml_in, whatlist)
c-----------------------------------------------------------------------
c
c**** SUBROUTINE read_namelist
c
c     Sami Saarinen, ECMWF, 14/6/95; 17/10/95 altered
c
c**   PURPOSE
c     -------
c
c     Reads some crucial NAMELISTs from NML-file
c
c**   INTERFACE
c     ---------
c
c     CALL read_namelist(log_io)
c
c     where:
c        integer, intent(in)       :: log_io = STDOUT
c
c**   EXTERNALS
c     ---------
c
c     POSNAM   - Positions NAMELIST
c
c
c**   MODIFICATIONS
c     -------------
c
c
c**   NOTES
c     -----
c
c     This is coded in Fortran-90
c
c-----------------------------------------------------------------------


      USE YOMSTDIN
      USE YOMPARALLEL, ONLY : COLLECT_NODE,NPROCA   ,NPROCB   ,
     &            MAX_MSGLEN,MAX_MSGLAG,NTREE    ,LBARRIER ,LMERGE
      USE YOMWT
      USE distio     , only : dist_open, dist_close
      USE yomvirt    , only : vnprocA, vnprocB, forced_virtual

      implicit none
      integer, intent(in)       :: log_io, nml_in
      character*(*), intent(in) :: whatlist
! === END OF INTERFACE BLOCK ===

#include "namstdin.h"
#include "namsort.h"
#include "nammatchup.h"
#include "namwt.h"

      INTERFACE
#include "posnam3.h"
#include "dump_namelist.h"
      END INTERFACE

      integer max_name_list, j, ierr
      parameter (max_name_list = 4)
      character*32 name_list(max_name_list)
      character*4  where
      character(len=len(nmlfile)) cl_nmlfile

      name_list(1) = 'NAM_STDIN'
      name_list(2) = 'NAM_SORT'
      name_list(3) = 'NAM_MATCHUP'
      name_list(4) = 'NAM_WT'

      where = 'OPEN'

      write(log_io,*)'READ_NAMELIST: Opening namelist file "'//
     $     trim(adjustl(nmlfile))//'" ...'
c     open(nml_in, file=nmlfile, status='old', err=99, iostat=ierr)
      call dist_open(nml_in, file=nmlfile, status='old', iostat=ierr,
     $     localfile=cl_nmlfile)
      if (ierr /= 0) goto 99

      where = 'READ'
      do j=1,max_name_list
         if ( whatlist == '*' .or. 
     $        index(whatlist,'/'//trim(name_list(j))//'/') > 0 ) 
     $        then

            write(log_io,*)'READ_NAMELIST: Reading namelist "'//
     $           trim(adjustl(name_list(j)))//'" ...'

c--            call posnam(log_io, nml_in, name_list(j))
            call posnam3(log_io, nml_in, name_list(j))

            if (j == 1) then
               read(nml_in, NML=NAM_STDIN, err=99, iostat=ierr)
               CALL dump_namelist(log_io,'NAM_STDIN')
            elseif (j==2) then
               read(nml_in, NML=NAM_SORT, err=99, iostat=ierr)
               CALL dump_namelist(log_io,'NAM_SORT')
            elseif (j==3) then
               read(nml_in, NML=NAM_MATCHUP, err=99, iostat=ierr)
               CALL dump_namelist(log_io,'NAM_MATCHUP')
            elseif (j==4) then
               read(nml_in, NML=NAM_WT, err=99, iostat=ierr)
               CALL dump_namelist(log_io,'NAM_WT')
            endif
         endif
      enddo

c     close(nml_in)
      call dist_close(nml_in, file=cl_nmlfile)
      return

 99   continue
      write(log_io,*)
     $     '*** Error in READ_NAMELIST: iostat=',ierr,
     $     ' in '//where//'()-stmt'
      write(NULOUT,*)
     $     '*** Error in READ_NAMELIST: iostat=',ierr,
     $     ' in '//where//'()-stmt'
      call endrun
      END SUBROUTINE read_namelist



