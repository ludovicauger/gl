SUBROUTINE create_archive(lunarch,maxlev_type,    &
                          larchive,        &
                          mars_database,   &
                          mars_type,       &
                          mars_stream,     &
                          mars_exp,        &
                          mars_class,      &
                          table)

 USE types

 IMPLICIT NONE

 ! Input
 INTEGER, INTENT(IN) :: lunarch,maxlev_type
 LOGICAL, INTENT(IN) :: larchive
 CHARACTER(LEN=*), INTENT(IN) :: mars_database,     &
                                 mars_type,         &
                                 mars_stream,       &
                                 mars_exp,          &
                                 mars_class

 TYPE (type_lev), INTENT(IN)  :: table(maxlev_type)

 ! Local

 INTEGER :: i,ii,ind1,                &
            first_lev,last_lev

 CHARACTER(LEN=500) :: ctmp  ='',      &
                       cdum  ='',      &
                       cpar  ='',      &
                       ctime =''


         !
         !     here follows the creation of the MARS Archive script 'archiving_script.ksh'
         !     ---------------------------------------------------------------------------
   
         !     N.B.!  It is necessary to list the parameters in param exactly in the order 
         !     they were written to the source file. 
         !     Hence it is practical to create the archiving script in here where the order is found out.
         !     the syntax for param is par.tab (parameter code . table 2 version which is 001 for HIRLAM)
         !     each par.tab separated by /
         !

         if ( larchive ) then
            ctmp='archiving_script.ksh'
         else
            ctmp='retrieve_script.ksh'
         endif
         open(lunarch,file=ctmp)

         write(6,'(2a)')TRIM(ctmp),' will be created.'

         !     write the start of the archiving script to fort.lunarch
         write(lunarch,'(a)')'#!/bin/ksh'
         write(lunarch,'(a)')'set -vxe'
         write(lunarch,'(a,i4.4)')
         write(lunarch,'(a)')'cat >  marsarch <<@@'

         !     then write the MARS 'archive' instructions
         do i=1,maxlev_type

         if ( table(i)%levtype == 0 ) cycle

         if ( larchive ) then
            write(lunarch,'( a)')               'archive,'
         else
            write(lunarch,'( a)')               'retrieve,'
         endif

         ind1=index(mars_database,'  ')
         write(lunarch,'(3a)')               '    database   =',mars_database(1:ind1-1),','
         write(lunarch,'(3a)')               '    class      =',mars_class,','
         write(lunarch,'(3a)')               '    type       =',mars_type,','
         write(lunarch,'(3a)')               '    stream     =',mars_stream,','
         write(lunarch,'(3a)')               '    expver     =',mars_exp,','

         ctmp = ''
         WRITE(ctmp,'(I8.8)')table(i)%dates(1)
         do ii=2,table(i)%ndates
            WRITE(ctime,'(I8.8)')table(i)%dates(ii)
            ctmp = TRIM(ctmp)//'/'//ctime
         enddo
         write(lunarch,'(3a)')               '    date       =',TRIM(ctmp),','

         ctmp = ''
         WRITE(ctmp,'(I2.2)')table(i)%times(1)
         do ii=2,table(i)%ntimes
            WRITE(ctime,'(I2.2)')table(i)%times(ii)
            ctmp = TRIM(ctmp)//'/'//ctime
         enddo
         write(lunarch,'(3a)')               '    time       =',TRIM(ctmp),','

         write(lunarch,'(3a)')               '    step       =',table(i)%cstep,','

         select case (table(i)%levtype)
         case(100)
            ! Pressure levels
            write(lunarch,'(a)')             '    levtype    =pl,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case(109)
            ! Model levels
            write(lunarch,'(a)')             '    levtype    =ml,'
            write(lunarch,'(a,2(i3.3,a4))')  '    level      =',table(i)%minlev,'/to/',table(i)%maxlev,','
         case(160)
            ! Depth belov sea surface
            write(lunarch,'(a)')             '    levtype    =dp,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case (102)
            ! Mean sea level 
            write(lunarch,'(a)')             '    levtype    =msl,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case (103)
            ! Mean sea level for MSLP
            write(lunarch,'(a)')             '    levtype    =sfc,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case (008)
            ! Top of atmosphere
            write(lunarch,'(a)')             '    levtype    =toa,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case (105)
            write(lunarch,'(a)')             '    levtype    =height,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case default
            WRITE(6,*)'No such leveltype included in hirmar, abort!'
            CALL abort
         end select

         cpar = ''
         select case (table(i)%levtype)

         case(109)
            first_lev = table(i)%d(1)%lev
            do ii=1,table(i)%nrec
               if ( table(i)%d(ii)%lev /= first_lev ) exit
               if ( ii > 1 ) cpar = trim(cpar)//'/'
               write(cdum,'(i3.3,a1,i3.3)')table(i)%d(ii)%param,'.',table(i)%d(ii)%table
               cpar = trim(cpar)//trim(cdum)
            enddo
         case default
            cdum = ''
            cpar = ''
            write(cpar,'(i3.3,a1,i3.3)')table(i)%d(1)%param,'.',table(i)%d(1)%table
            do ii=2,table(i)%nrec
               write(cdum,'(i3.3,a1,i3.3)')table(i)%d(ii)%param,'.',table(i)%d(ii)%table
               if ( index(TRIM(cpar),TRIM(cdum)) > 0 ) cycle
               cpar = trim(cpar)//'/'//trim(cdum)
            enddo
         end select

         write(lunarch,'(3a)')               '    param      =',trim(cpar),','

         if ( larchive ) then
            write(lunarch,'(3a)')               '    source     ="',trim(table(i)%outfile),'"'
         else
            write(lunarch,'(3a)')               '    target     ="return_',trim(table(i)%outfile),'"'
         endif

         enddo


         write(lunarch,'(a)')'@@'
         write(lunarch,'(a)')'mars < marsarch'
         write(lunarch,'(a)')'rm -f marsarch'
         write(lunarch,'(a)')'exit'

         close(lunarch)

END SUBROUTINE create_archive
