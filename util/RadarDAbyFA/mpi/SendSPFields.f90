        subroutine SendSPFields

        use mod_kons,  only : jpim
        use mod_nml, only : verboselev
        use mod_domain, only : nlevmod, GMVSP_W, GMVSPVOR, GMVSPDIV, GMVSPT, GMVSPPS 
        use mod_flds, only : iptsparr, SP_W, SPVD, SPVD2, SPVOR, SPDIV, SPT, SPPD, SPPD2, SPPS, SP_FI, SP_SHD, SP_GWRHS 

        use mod_mpi
        use mod_luio, only : nout

        implicit none
     
        integer(kind=jpim) :: jtsk, count, tag, ierror, isp1, isp2, spdim 
        logical :: lprint=.FALSE.

        ierror=0
        if ( verboselev > 0 ) lprint=.TRUE. 

        SELECT CASE ( mytask ) 

        CASE ( 0 )

        nsentspcks=0

        SENDMPI : do jtsk=0,ntasks-1

        isp1=iptsparr(jtsk+1,1)
        isp2=iptsparr(jtsk+1,2)
        spdim=iptsparr(jtsk+1,3)

        if ( jtsk == mytask ) then

        SPVOR(1:nlevmod,1:spdim) = GMVSPVOR(1:nlevmod,isp1:isp2)
        SPDIV(1:nlevmod,1:spdim) = GMVSPDIV(1:nlevmod,isp1:isp2)

        SP_W(1:nlevmod,1:spdim) = GMVSP_W(1:nlevmod,isp1:isp2)
        SPT(1:nlevmod,1:spdim)  = GMVSPT(1:nlevmod,isp1:isp2)
        SPPS(1:spdim)           = GMVSPPS(isp1:isp2) 

        cycle SENDMPI 

        endif

        nsentspcks=nsentspcks+1

        tag=1000+jtsk
        count=spdim*nlevmod
        call MPI_SEND(GMVSPVOR(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1050+jtsk
        count=spdim*nlevmod
        call MPI_SEND(GMVSPDIV(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1100+jtsk
        count=spdim*nlevmod
        call MPI_SEND(GMVSP_W(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1150+jtsk
        count=spdim*nlevmod
        call MPI_SEND(GMVSPT(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1200+jtsk
        count=spdim
        call MPI_SEND(GMVSPPS(isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        if ( lprint ) then

        write(nout(myproc),*) 'GMVSPVOR @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPVOR(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPVOR(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPVOR(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPVOR(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPVOR(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPDIV @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPDIV(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPDIV(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPDIV(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPDIV(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPDIV(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSP_W @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSP_W(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSP_W(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSP_W(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSP_W(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSP_W(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPT @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPT(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPT(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPT(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPT(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPT(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPPS @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPPS(isp1:isp2)),' maxloc ',maxloc(GMVSPPS(isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPPS(isp1:isp2)),' minloc ',minloc(GMVSPPS(isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPPS(isp1:isp2))

        endif

        enddo SENDMPI

        CASE ( 1: )

        spdim=iptsparr(mytask+1,3)

        tag=2000+mytask
        count=spdim*nlevmod 
        call MPI_SEND(SPVOR(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2050+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPDIV(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2100+mytask
        count=spdim*nlevmod
        call MPI_SEND(SP_W(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2150+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPVD(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2151+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPVD2(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2200+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPT(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2250+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPPD(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2300+mytask
        count=spdim
        call MPI_SEND(SPPS(1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2350+mytask
        count=spdim*nlevmod
        call MPI_SEND(SP_FI(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2400+mytask
        count=spdim*nlevmod
        call MPI_SEND(SP_SHD(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2450+mytask
        count=spdim*nlevmod
        call MPI_SEND(SP_GWRHS(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2500+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPPD2(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        if ( lprint ) then

        write(nout(myproc),*) 'SPVOR @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPVOR(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPVOR(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPVOR(1:nlevmod,1:spdim)),' minloc ',minloc(SPVOR(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPVOR(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPDIV @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPDIV(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPDIV(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPDIV(1:nlevmod,1:spdim)),' minloc ',minloc(SPDIV(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPDIV(1:nlevmod,1:spdim))
 
        write(nout(myproc),*) 'SP_W @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SP_W(1:nlevmod,1:spdim)),' maxloc ',maxloc(SP_W(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SP_W(1:nlevmod,1:spdim)),' minloc ',minloc(SP_W(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SP_W(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPVD @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPVD(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPVD(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPVD(1:nlevmod,1:spdim)),' minloc ',minloc(SPVD(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPVD(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPVD2 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPVD2(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPVD2(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPVD2(1:nlevmod,1:spdim)),' minloc ',minloc(SPVD2(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPVD2(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPT @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPT(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPT(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPT(1:nlevmod,1:spdim)),' minloc ',minloc(SPT(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPT(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPPD @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPPD(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPPD(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPPD(1:nlevmod,1:spdim)),' minloc ',minloc(SPPD(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPPD(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPPS @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(SPPS(1:spdim)),' maxloc ',maxloc(SPPS(1:spdim))
        write(nout(myproc),*) ' min=',minval(SPPS(1:spdim)),' minloc ',minloc(SPPS(1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPPS(1:spdim))

        endif

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine SendSPFields
