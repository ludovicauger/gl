program main
 use cope_odb_server_mod
 use mpl_module, only : mpl_init, mpl_nproc, mpl_myrank, mpl_barrier, mpl_broadcast, mpl_end
 use yomhook   , only : lhook, dr_hook

 implicit none

 integer(kind=jpin)                :: rc
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: ydodb => null()
 integer(kind=jpin)                :: nproc, procid
 integer(kind=jpin)                :: npools, npools_per_group_per_pe
 integer(kind=jpin)                :: ngroups
 character(len=strlen)             :: config_filename
 character(len=strlen)             :: andate_str, antime_str, npools_per_group_per_pe_str
 real(kind=jprl)                   :: zhook_handle

 if (lhook) call dr_hook('cope_demonstrator',0,zhook_handle)

 call mpl_init()

 nproc  = mpl_nproc()
 procid = mpl_myrank()

 ! Pick up command arguments: npools, andate, antime
 call get_command_argument(1,npools_per_group_per_pe_str)
 call get_command_argument(2,andate_str)
 call get_command_argument(3,antime_str)
 call get_command_argument(4,config_filename)

 read(npools_per_group_per_pe_str,'(i6)') npools_per_group_per_pe
 ngroups = 1  ! TODO: this really comes from the config file... For this test just assume single group
 npools = nproc * ngroups * npools_per_group_per_pe

 ! Initialize the dbase object
 call db_factory%init("odb1")
 ydodb => db_factory%create_dbase(nproc,procid)

 rc = ydodb%open("ECMA","new",npools=npools)

 ! Populate database from ODB server
 call cope_read_from_odb_server(ydodb,andate_str,antime_str,npools_per_group_per_pe,config_filename)

 ! Write output to disk
 rc = ydodb%close(save=.true.)

 ! Tidy up
 call ydodb%destroy()
 call db_factory%final()

 if (lhook) call dr_hook('cope_demonstrator',1,zhook_handle)
 
 call mpl_end()
 
end program main
