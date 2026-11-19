! Native obs_seq inspection and variance-only editing for SEVIRI WV errors.
program seviri_obs_errors
use types_mod, only: r8, MISSING_R8
use utilities_mod, only: initialize_utilities, finalize_utilities
use obs_sequence_mod
use obs_def_mod
use obs_kind_mod, only: get_name_for_type_of_obs
use obs_def_rttov_mod, only: get_visir_metadata
use location_mod, only: get_location, set_location, query_location, VERTISPRESSURE
use time_manager_mod, only: get_time
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
type(obs_sequence_type) :: seq
type(obs_type) :: obs, next
type(obs_def_type) :: def
character(len=1024) :: mode, infile, outfile, varfile
character(len=64) :: name, meta
integer :: u, v, i, j, oc, tc, day, sec, plat, sat, sensor, channel, ios, row
real(r8), allocatable :: values(:), qc(:)
real(r8) :: xyz(3), variance, truth, quality, az, ze, saz, sze, spec, pressure
logical :: found, last
call get_command_argument(1, mode)
call get_command_argument(2, infile)
call get_command_argument(3, outfile)
if (trim(mode)/='inspect' .and. trim(mode)/='patch' .and. trim(mode)/='patch-height') &
 error stop 'Use inspect IN OUT.csv or patch[-height] BASE OUT ROWS'
call initialize_utilities('seviri_obs_errors')
call static_init_obs_sequence()
call read_obs_seq(trim(infile), 0, 0, 0, seq)
call init_obs(obs, get_num_copies(seq), get_num_qc(seq))
call init_obs(next, get_num_copies(seq), get_num_qc(seq))
allocate(values(get_num_copies(seq)), qc(get_num_qc(seq)))
oc=0; tc=0
do j=1,get_num_copies(seq)
 meta=trim(get_copy_meta_data(seq,j))
 if (trim(meta)=='observations' .or. trim(meta)=='observation') oc=j
 if (trim(meta)=='truth') tc=j
enddo
if (oc==0) error stop 'Missing observation copy'
if (trim(mode)=='inspect') then
 open(newunit=u,file=trim(outfile),status='replace',action='write')
 write(u,'(a)') 'index,kind,sat_id,channel,observed,truth,qc,variance,longitude,latitude,vertical,'// &
  'day,second,sat_az,sat_ze,metadata_key,which_vert'
else
 call get_command_argument(4,varfile)
 open(newunit=v,file=trim(varfile),status='old',action='read')
endif
found=get_first_obs(seq,obs)
if (.not.found) error stop 'Empty sequence'
do i=1,get_num_obs(seq)
 call get_obs_def(obs,def)
 name=get_name_for_type_of_obs(get_obs_def_type_of_obs(def))
 if (trim(name)/='MSG_3_SEVIRI_TB' .and. trim(name)/='MSG_4_SEVIRI_TB') error stop 'SEVIRI-only updater'
 call get_visir_metadata(get_obs_def_key(def),az,ze,saz,sze,plat,sat,sensor,channel,spec)
 if (plat/=12 .or. sensor/=21 .or. (channel/=5 .and. channel/=6)) error stop 'Only SEVIRI WV channels 5/6 supported'
 if (trim(mode)=='inspect') then
  call get_obs_values(obs,values)
  call get_qc(obs,qc)
  quality=0.0_r8
  if(size(qc)>0) quality=maxval(qc)
  truth=MISSING_R8
  if(tc>0) truth=values(tc)
  xyz=get_location(get_obs_def_location(def))
  call get_time(get_obs_def_time(def),sec,day)
  write(u,'(*(g0,:,","))') i,trim(name),sat,channel,values(oc),truth,quality, &
   get_obs_def_error_variance(def),xyz,day,sec,az,ze,get_obs_def_key(def), &
   int(query_location(get_obs_def_location(def)))
 else
  if(trim(mode)=='patch-height') then
   read(v,*,iostat=ios) row,variance,pressure
  else
   read(v,*,iostat=ios) row,variance
  endif
  if(ios/=0) error stop 'Missing variance row'
  if(row/=i .or. .not.ieee_is_finite(variance) .or. variance<=0) error stop 'Invalid variance row'
  call set_obs_def_error_variance(def,variance)
  if(trim(mode)=='patch-height') then
   if(.not.ieee_is_finite(pressure) .or. pressure<=0.0_r8 .or. pressure>110000.0_r8) &
    error stop 'Invalid localization pressure in Pa'
   if(int(query_location(get_obs_def_location(def)))/=VERTISPRESSURE) &
    error stop 'Height patch requires pressure-coordinate base observations'
   xyz=get_location(get_obs_def_location(def))
   call set_obs_def_location(def,set_location(xyz(1),xyz(2),pressure,VERTISPRESSURE))
  endif
  call set_obs_def(obs,def)
  call set_obs(seq,obs,get_obs_key(obs))
 endif
 call get_next_obs(seq,obs,next,last)
 if(last) exit
 obs=next
enddo
if(i/=get_num_obs(seq)) error stop 'Sequence count mismatch'
if(trim(mode)=='inspect') then
 close(u)
else
 read(v,*,iostat=ios) row,variance
 if(ios>=0) error stop 'Extra variance rows'
 close(v)
 call write_obs_seq(seq,trim(outfile))
endif
call finalize_utilities()
end program
