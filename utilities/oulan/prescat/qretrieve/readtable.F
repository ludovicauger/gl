        SUBROUTINE READTABLE

c       Reads a table for inversion, from 'nscat1_inversion2.dat'
c
c
c       Method:
c               It reads sigma0's, stored in a table, which will then have
c               four entries:
c
c                       Table(>wspeed,>wdirection,>incangle,>pol)
c
c                       table_dimension = nWsStep x nWdStep x nThetaStep x 2
c
c               This table will be used for interpolation in the inversion
c               process.
c       Note:   The table stored in the file (table_re) has 1 to 37 azimut
c               indices (iazi), such that azi is calculated as:
c               azi=5.*(nazi-1) >> 0. to 180. degrees
c               The table that we want to use in the inversion (table) will
c               have 1 to 73 iazi, so that with the same step azi will go
c               from 0. to 360. degrees. This table enlargement will be done in
c               this routine, so that the inversion routine receives the
c               full table already. But such an enlargement does not add any
c               information to the table, since it is simmetrical with
c               respect to 180. degrees.
c
c       Update: 01-02-01: new qscat1 table has been included
c               It is interpolated to the nscat2 resolution:
c               linear in sigma       for u>umin; 
c               linear in sqrt(sigma) for u<umin.
c               Hans Hersbach
c
c       Input:  - none
c       Consistency with other parameters in the program:
c               - nWsStep(100),nWdStep(37),nThetaStep(52):
c                       Number of steps of the wind grid
c               - WsStep(0.5), WdStep(5.), ThetaStep(1.):
c                       Size of wind grid steps
c               - WsMin,WsMax,WdMin,WdMax,ThetaMin,ThetaMax: Limits of the
c                       wind grid values
c       Output: - Table (nWsStep,nWdStep,nThetaStep,2): Array containing the
c                       sigma0 corresponding to the mentioned wind/polarization

c                       grid
c
c       Externals: NONE

c       Modifications.
c            C. Payan    *Meteo France*   June 2004
c               modification pour DIAPASON

        USE QTABDATA

        real, parameter :: MISSING = -777.77

        real, parameter :: wlin = 6.0
        real    qmm,qmp,qpm,qpp,qinp

        integer itheta,iwd,iws,ipol
        double precision    table_re(nWsStep,73,nThetaStep,2)
        double precision    qscat1_table(40:60,0:50,0:90)

c============ Welcome message:
c       print*,' *** WELCOME TO READTABLE *** '

        write(*,*)'LQTABLE =',LQTABLE
        if(.NOT.LQTABLE) then
           print*,'opening nscat2.table'
           open(333,file='nscat2.table',
     &              form='unformatted',action='read')
           read(333)table_re
           close(333)
        else
           print*,'opening qscat1.table'
           open(333,file='qscat1.table',
     &              form='unformatted',action='read')
           read(333)qscat1_table
           close(333)

c          Interpolate to table_re format
           table_re(:,:,:,:)=MISSING

           do iwspeed=1,nWsStep
             wspeed=wsMin+(iwspeed-1)*WsStep
             ispeedm=int(wspeed)
             ispeedp=min(ispeedm+1,50)
             xspd=wspeed-ispeedm

             do iwdir=1,73
              wdir=(iwdir-1)*WdStep
              idirm=int(wdir/2.0)
              idirp=min(idirm+1,90)
              xdir=(wdir-2.0*idirm)/2.0

              do iang=40,60
               iangle=iang-16+1
               if(iang.le.50) then  ! horizontal polarization
                 ipol=2
               else                 ! vertical   polarization
                 ipol=1
               endif

               qmm=qscat1_table(iang,ispeedm,idirm)
               qmp=qscat1_table(iang,ispeedm,idirp)
               qpm=qscat1_table(iang,ispeedp,idirm)
               qpp=qscat1_table(iang,ispeedp,idirp)

c              For small wind speeds, sigma ~ u*u
               if(wspeed.lt.wlin) then
                 qmm=sqrt(qmm)
                 qmp=sqrt(qmp)
                 qpm=sqrt(qpm)
                 qpp=sqrt(qpp)
               endif

               qinp= (1.-xspd)*(1.-xdir)*qmm+
     +               (1.-xspd)*(   xdir)*qmp+
     +               (   xspd)*(1.-xdir)*qpm+
     +               (   xspd)*(   xdir)*qpp

               if(wspeed.lt.wlin)qinp=qinp*qinp

               table_re(iwspeed,iwdir,iangle,ipol)=qinp
              enddo
             enddo
           enddo
        endif         

c       ndimtablere=nWsStep*73*nThetaStep*2
c       call minmax(a,ndimtablere,-10.,+10.,aoldmin,aoldmax)
c       print*,aoldmin,aoldmax

        do ipol = 1,2
          do itheta = 1,nThetaStep
            do iwd = int(nWdstep/2)+1,nWdstep
              do iws = 1,nWsStep
                table(iws,iwd,itheta,ipol) =
     &                  table_re(iws,iwd-int(nWdstep/2),itheta,ipol)
              enddo
            enddo
            do iwd = 1,int(nWdstep/2)
              do iws = 1,nWsStep
                table(iws,iwd,itheta,ipol) =
     &                  table(iws,nWdstep-iwd+1,itheta,ipol)
              enddo
            enddo
          enddo
        enddo

        !checking if table correctly enlarged
        do ipol=1,2
          do itheta = 1,nThetaStep
            do iws = 1,nWsStep
              if(       (table(iws,int(nWdstep/2),itheta,ipol)
     &                  .ne.
     &                   table(iws,int(nWdstep/2)+2,itheta,ipol))
     &                  .or.
     &                  (table(iws,1,itheta,ipol)
     &                  .ne.
     &                   table(iws,nWdstep,itheta,ipol))
     &          )print*,'error ampliacion table'
            enddo
          enddo
        enddo


!!      do ipol = 1,2
!!        do itheta = 1,nThetaStep-1
!!          do iwd = 1,nWdstep
!!            do iex = 0,9
!!              do iws = 1,nWsStep
!!                xtable(iws,iwd,itheta*10+iex,ipol) =
!!   &             table(iws,iwd,itheta,ipol)+
!!   &            (table(iws,iwd,itheta+1,ipol)-
!!   &             table(iws,iwd,itheta,ipol))/10.*real(iex)
!!              enddo
!!            enddo
!!          enddo
!!        enddo
!!      enddo

        return
        end
