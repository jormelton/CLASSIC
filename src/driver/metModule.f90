!> \file
!> Performs disaggregation of input meteorological forcing arrays to the model physics timestep
!! @author V. Arora, J. Melton
module metDisaggModule

  use modelStateDrivers, only : metInputTimeStep, metTime, metFss, metfracFsf,&
                                metFdl, metPre, metTa, metQa, metUv, metPres, &
                                metFracSnow, metSnow
  use generalUtils,      only : closeEnough, findLeapYears
  use classicParams,     only : pi

  use, intrinsic :: iso_fortran_env, only: r8=>real64

  implicit none

  public :: disaggMet
  public :: makebig
  public :: stepInterpolation
  public :: linearInterpolation
  public :: precipDistribution
  public :: diurnalDistribution
  public :: zenithAngles
  public :: daylightIndices
  public :: distributeDiurnally
  public :: timeZone
  public :: timeShift
  public :: setMetIndex
  public :: updateMetIndex

  integer :: numberPhysInMet      !< Number of physics timesteps that fit into one MET input file timestep
  integer :: numberMetInputinDay  !< Number of MET input file timesteps that fit into one day
  integer :: tslongCount          !< Number of physics timesteps in the original met arrays
  integer :: shortSteps           !< Number of physics timesteps in one day
  
contains

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_disaggMet
  !! @{
  !> Main subroutine to disaggregate input meteorology to that of the physics timestep

  subroutine disaggMet (longitude, latitude, arrayDOYs) ! longitude, latitude

    use classicParams, only : delt, c_switch

    implicit none

    real, intent(in)    :: longitude, latitude  ! in degrees
    integer, intent(inout) :: arrayDOYs(:)   !< Array to fill with last days of year
    integer             :: vcount, vcountPlus, i

    !> First check that we should be doing the disaggregation. If we are already
    !! at the needed timestep (delt) then we can return to the main. The limit
    !! of 1 second is reasonable considering most delt are around 1800 s.
    if (closeEnough(metInputTimeStep,delt,1.)) then
      return
    end if

    !> Determine how many physics timesteps fit into a metInputTimeStep
    numberPhysInMet = nint(metInputTimeStep / delt)

    !> Determine how many metInputTimeStep fit into a day
    numberMetInputinDay = int(86400./metInputTimeStep)
    
    !> Determine the number of physics timesteps that fit in a day
    shortSteps = numberPhysInMet * numberMetInputinDay

    !> Compute the timestep count (both original timestep and the needed one)
    tslongCount = size(metTime)              ! original timesteps
    
    ! needed number of timesteps at the physics timestep
    vcount = tslongCount * numberPhysInMet
    
    !> Add two extra days to the vcount since we need them for interpolation of the
    !! first and last days of our time period
    vcountPlus = vcount + 2 * numberPhysInMet * numberMetInputinDay

    !> If we have read in the snow flux, we want to convert that to a fraction
    !! of the total so that we can later just apply it to the total after
    !! the precipDistribution. So calculate it now.
    if (allocated(metSnow)) then
      if (.not. allocated(metFracSnow)) allocate(metFracSnow(size(metSnow)))
      do i = 1,size(metSnow)
        if (metPre(i) > 0.) then
          metFracSnow(i) = max(0., min(1.0, metSnow(i) / metPre(i)))
        else ! because metPre is total, if it is 0 then snow must be too.
          metFracSnow(i) = 0.
        end if 
      end do 
      ! The rest of the work here is done on metFracSnow. At the end we will
      ! recreate metSnow but now on the expanded arrays.
      deallocate(metSnow)
    end if 
    
    !> Expand original MET data to physics timestep. This increases the array size
    !! and puts the old values within the larger array. It also duplicates the first
    !! and last days for the interpolation. This also expands the time array (metTime)
    call makebig(vcount, vcountPlus)

    !> Perform the interpolations that are either step (for longwave), linear (for
    !! for air temperature, specific humidity, wind, pressure), randomly distributed
    !! over a number of wet timesteps (precip), or diurnally distributed (shortwave)
    call stepInterpolation(metFdl)
    call linearInterpolation(metTa)
    call linearInterpolation(metQa)
    call linearInterpolation(metUv)
    call linearInterpolation(metPres)
    !> We may have snow flux as an input file, if so we still only disaggregate the 
    !! total precip. using precipDistribution. Later in atmosphericVarsCalc we apply
    !! the fraction of precipitation that is snow to the total to find out how much
    !! of the total is snow vs. rain.

    !! Modified disaggregation, when only 2 physics time steps are in the meteorological
    !! forcing time steps (e.g., when interpolating from hourly forcings to half-hourly
    !! model time steps), so that in this case  the step interpolation is used for 
    !! precipitation instead of the random distribution.
    if (numberPhysInMet == 2) then
      call stepInterpolation(metPre)
    else
      call precipDistribution(metPre)
    end if  

    !! Note we use the stepInterpolation and thus have constant fractions of snow vs.
    !! rain within any met forcing timestep, e.g. 6 hours, for each physics timestep.
    if (allocated(metFracSnow)) call stepInterpolation(metFracSnow)

    !! Modified disaggregation, when only 2 physics time steps are in the meteorological
    !! forcing time steps (e.g., when interpolating from hourly forcings to half-hourly
    !! model time steps), so that in this case the linear interpolation is used for the 
    !! shortwave radiation instead of the diurnal distribution.
    !! Note: another possibility would be to use the step interpolation instead of linear
    !! interpolation.
    if (numberPhysInMet == 2) then
      call linearInterpolation(metFss)
    else
      call diurnalDistribution(metFss, latitude, arrayDOYs)
    end if  

    !> metfracFsf is the fraction of total incoming SW that is diffuse so we use
    !! linear interpolation
    if (allocated(metfracFsf))call linearInterpolation(metfracFsf)

    !> Adjust the met arrays for the timezone relative to Greenwich and also
    !! trim off the added two days.
    call timeShift(timeZone(longitude), vcount, vcountPlus)

    !> Now find back the snow flux in the larger arrays
    if (allocated(metFracSnow)) then
      if (.not. allocated(metSnow)) allocate(metSnow(size(metPre)))
      metSnow = metFracSnow * metPre
      deallocate(metFracSnow)
    end if 

  end subroutine disaggMet
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_makebig
  !! @{
  !> Expands the meteorological variable arrays so they can accomodate the amount of
  !! timesteps on the physics timestep. Also copies the first day and last day values
  !! into the array to give a startday -1 and endday + 1 values for the interpolations.
  !! While we are at it we also expand the time array
  subroutine makebig(vcount, vcountPlus)

    use classicParams, only : delt

    implicit none

    integer, intent(in) :: vcount
    integer, intent(in) :: vcountPlus
    real, allocatable, dimension(:) :: tmpFss, tmpfracFsf, tmpFdl, tmpPre, tmpTa, tmpQa, tmpUv, tmpPres, tmpFracSnow
    real(r8), allocatable, dimension(:) :: tmpTime
    integer :: i, j, timePlusTwoDays
    logical :: diffusAvail = .false.    !< True if we have read in incoming diffuse shortwave radiation from a file.
    logical :: snowFracAvail = .false.  !< True if we have snow fraction of total precipitation from a file.

    !> Check if we have the diffuse radiation field
    if (allocated(metfracFsf)) diffusAvail = .true.
    if (allocated(metFracSnow)) snowFracAvail = .true.

    !> Transfer the present contents of the met*** arrays to temp ones.
    call move_alloc(metFss, tmpFss)
    if (diffusAvail) call move_alloc(metfracFsf, tmpfracFsf)
    call move_alloc(metFdl, tmpFdl)
    call move_alloc(metPre, tmpPre)
    if (snowFracAvail) call move_alloc(metFracSnow, tmpFracSnow)
    call move_alloc(metTa, tmpTa)
    call move_alloc(metQa, tmpQa)
    call move_alloc(metUv, tmpUv)
    call move_alloc(metPres, tmpPres)
    call move_alloc(metTime, tmpTime)

    !> Allocate the met*** arrays in preparation to fill with old contents
    !! the allocated size is now including the met on the physics timestep.
    !! The shortwave and precipitation arrays don't require the extra two
    !! padding days.
    allocate(metFss(vcountPlus), metFdl(vcountPlus), metPre(vcountPlus), metTa(vcountPlus), &
             metQa(vcountPlus), metUv(vcountPlus), metPres(vcountPlus), metTime(vcount))

    ! initialize to zero so they are not filled in with random value by the compiler
    metFdl = 0. ; metFss = 0. ; metPre = 0. ; metTa = 0. ; metQa = 0. ; metUv = 0. ; metPres = 0.

    ! Do the same for the diffuse (if needed)
    if (diffusAvail) then
      allocate(metfracFsf(vcountPlus))
      metfracFsf = 0.
    end if 

    ! Do the same for the snow (if needed)
    if (snowFracAvail) then
      allocate(metFracSnow(vcountPlus))
      metFracSnow = 0.
    end if 

    !> The remainder of the meteorological variables need to have a couple extra
    !! days pinned on,one at the start and one at the end.
    timePlusTwoDays = tslongCount + 2 * numberMetInputinDay

    !> Now fill the newly expanded arrays with the values you have in the position
    !! of their timesteps
    do j = 1,timePlusTwoDays
      if (j < numberMetInputinDay + 1) then ! Then copy the first day into that time
        i = j
      else if (j > (timePlusTwoDays - numberMetInputinDay)) then ! Copy the last day into that time
        i = j - (2 * numberMetInputinDay)
      else ! use the value for that time
        i = j - numberMetInputinDay
      end if
      metFdl ((j - 1) * numberPhysInMet + 1) = tmpFdl(i)
      metFss ((j - 1) * numberPhysInMet + 1) = tmpFss(i)
      if (diffusAvail) metfracFsf ((j - 1) * numberPhysInMet + 1) = tmpfracFsf(i)
      metPre ((j - 1) * numberPhysInMet + 1) = tmpPre(i)
      if (snowFracAvail) metFracSnow ((j - 1) * numberPhysInMet + 1) = tmpFracSnow(i)
      metTa  ((j - 1) * numberPhysInMet + 1) = tmpTa(i)
      metQa  ((j - 1) * numberPhysInMet + 1) = tmpQa(i)
      metUv  ((j - 1) * numberPhysInMet + 1) = tmpUv(i)
      metPres((j - 1) * numberPhysInMet + 1) = tmpPres(i)
    end do

    !> Now expand the time dimension and fill in the values.
    do j = 1,tslongCount ! Don't need the buffer days so use tslongCount
      metTime((j - 1) * numberPhysInMet + 1) = tmpTime(j)
      do i = 1,numberPhysInMet - 1
        metTime((j - 1) * numberPhysInMet + 1 + i) = tmpTime(j) + i * delt / 86400.
      end do
    end do

    deallocate(tmpFss,tmpFdl,tmpPre,tmpTa,tmpQa,tmpUv,tmpPres,tmpTime)
    if (allocated(tmpfracFsf)) deallocate(tmpfracFsf)
    if (allocated(tmpFracSnow)) deallocate(tmpFracSnow)

  end subroutine makebig
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_stepInterpolation
  !! @{
  !> Step interpolation applies the same value across all physics timesteps
  subroutine stepInterpolation (var)

    implicit none

    real, intent(inout) :: var(:)
    integer            :: i, j, countr

    countr = size(var)

    do i = 1,countr / numberPhysInMet
      do j = 2,numberPhysInMet
        var((i - 1) * numberPhysInMet + j) = var((i - 1) * numberPhysInMet + 1)
      end do
    end do

  end subroutine stepInterpolation
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_linearInterpolation
  !! @{
  !> This method splits the dataset into intervals and performs linear interpolation of each individual interval
  subroutine linearInterpolation (var)

    implicit none

    real, intent(inout) :: var(:)
    integer             :: i, j, shortIntervals, start, endpt, countr
    real                :: t

    countr = size(var)

    ! Determine how many short intervals we'll process
    shortIntervals = countr / numberPhysInMet
    ! For every interval except the last one, do:
    do i = 1,shortIntervals - 1
      ! Copy the first value of the next interval to the last position of the current interval
      var(i * numberPhysInMet) = var(i * numberPhysInMet + 1)
    end do
    ! For the last interval, copy the first value of the interval to the last value
    var(countr) = var(countr - numberPhysInMet)

    ! For every interval
    do i = 1,shortIntervals
      ! Determine the start and end indices of the interval
      do j = 0,numberPhysInMet - 1
        start = (i - 1) * numberPhysInMet + 1
        endpt = i * numberPhysInMet
        ! Compute the interval offset
        t = real(j) / numberPhysInMet
        ! Compute the interpolated values based on the difference betweent the start and end as interval offset
        var(start + j) = var(start) + (var(endpt) - var(start)) * t
      end do
    end do

  end subroutine linearInterpolation
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_precipDistribution
  !! @{
  !> Precipitation distribution occurs randomly, but conservatively, over the number of wet timesteps.
  subroutine precipDistribution (var)

    use classicParams, only : delt, zero

    implicit none

    real, intent(inout)                :: var(:)
    integer                            :: i, j, k, T, start, endpt, countr, wetpds, attempts
    real                               :: temp, startpre, tolerance
    real, allocatable, dimension(:)    :: random
    integer, allocatable, dimension(:) :: sort_ind
    real, allocatable, dimension(:)    :: incomingPre, tmpvar
    logical                            :: needDistrib

    ! Set some initial conditions
    needDistrib = .true.
    attempts = 1

    allocate(random(numberPhysInMet), sort_ind(numberPhysInMet))

    countr = size(var)

    ! Loop through the metInputTimeStep timesteps (commonly 6 hr)

    ! Adjust the precip from mm/s to mm/6h (or mm/3h). The relationship below is
    ! derived for mm/6h originally.
    var = var * metInputTimeStep

    ! Save the incoming precip for balance check later
    allocate(incomingPre(countr), tmpvar(countr))
    incomingPre = var

    do while (needDistrib)
      do i = 1,countr/numberPhysInMet

        start = (i - 1) * numberPhysInMet + 1
        endpt = i * numberPhysInMet

        !> If precipitation for this metInputTimeStep is greater than 0, use formula
        !! to produce number of wet half hours

        if (var(start) > 0.) then

          startpre = var(start) * 1.E6 ! bump this up so we don't have problems due to truncation later.
          ! the numbers can be small so get truncated which leads to no balance.

          ! We expect precipitation for this relation to be in mm/6h
          wetpds = nint( &
                   max( &
                   min( &
                   abs(2.6 * log10(6.93 * var(start) ) ) &
                   , real(numberPhysInMet)) &
                   , 1.0) &
                   )

          ! Create an array of random numbers
          call random_number(random(:))

          ! Create an array of integers from 1 to numberPhysInMet
          do k = 1,numberPhysInMet
            sort_ind(k) = k
          end do

          ! Now use the random numbers to create a list of randomly sorted
          ! integers that will be used as indices later. Here the integers are
          ! sorted such that the highest integer :: ends up in the index of the largest
          ! random number. The sorting continues until integer :: 1 is in the index position
          ! of the smallest random number generated.

          do k = 1,numberPhysInMet
            do j = k,numberPhysInMet
              if (random(k) < random(j)) then
                temp = random(k)
                random(k) = random(j)
                random(j) = temp
                T = sort_ind(k)
                sort_ind(k) = sort_ind(j)
                sort_ind(j) = T
              end if
            end do
          end do

          ! Set all values in random to 0 in preparation for reassignment
          random(:) = 0.

          ! Produces random list of 1s and 0s
          do j = 1,wetpds
            call random_number(random(sort_ind(j)))
          end do

          random(:) = random(:) / sum(random(:))

          ! Check if random now sums to 1, if not readjust.
          if (sum(random(:)) /= 1.0) then
            random(:) = random(:) / sum(random(:))
          end if

          ! Disperse precipitiation randomly across the random indice
          k = 1
          do j = start,endpt
            ! Assign this time period its precipitation
            tmpvar(j) = random(k) * startpre
            k = k + 1
          end do

        else ! No precip, move on.
          wetpds = 0
          tmpvar(start:endpt) = 0.
        end if

      end do

      tmpvar = tmpvar * 1E-6 ! bump back down so it back in expected units.

      ! Balance check that we have conserved our precip

      if (kind(1.0) == r8) then
        tolerance=1.0e-5
      else
        !tolerance=5.0e-3
        tolerance=1.5e-1
      endif

      !if ((sum(tmpvar) - sum(incomingPre)) > 1.0e-5) then
      if ((sum(tmpvar) - sum(incomingPre)) > tolerance) then ! FLAG: EC - need to review ...
        if (attempts > 3) then
          print * ,'Warning: In precipDistribution,precip is not being conserved',sum(tmpvar),sum(incomingPre),sum(tmpvar)-sum(incomingPre)
          call errorHandler('metModule', - 2)
          return ! this is needed here as it ensures we don't get caught in a loop where it keeps failing but not moving on.
        else ! retry, could have just been a bad draw.
          needDistrib = .true.
          attempts = attempts + 1
        end if
      else
        ! All is well, finish up.
        needDistrib = .false.
      end if

    end do ! needDistrib

    ! So we now have the amount of precip in each physics timestep (mm/delt)
    ! we now need to then convert back to mm/s
    var = tmpvar / delt

    deallocate(random, sort_ind, incomingPre, tmpvar)

  end subroutine precipDistribution
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_diurnalDistribution
  !! @{
  !> Diurnal distribution over the entire timespan
  subroutine diurnalDistribution (shortWave, latitude, arrayDOYs)

    use classicParams, only : delt, c_switch

    implicit none

    real, intent(inout)                         :: shortWave(:)
    real, intent(in)                            :: latitude
    integer, intent(in)                         :: arrayDOYs(:)   !< Array to fill with last days of year
    integer                                     :: i, d, start, endpt, midday, k
    integer, allocatable                        :: daylightIndYear(:,:,:)
    real, allocatable                           :: zenithAngYear(:,:,:)
    real, allocatable                           :: zenithNoon(:,:)
    real                                        :: latRad
    real                                        :: swMean
    real, allocatable                           :: timesteps(:)
    logical                                     :: leapnow 
    integer, allocatable                        :: arrayDOYsplustwo(:)

    associate(actualMetStartYear  => c_switch%actualMetStartYear, &
              leap              => c_switch%leap)
      
    midday = shortSteps / 2 + 1

    allocate(timesteps(shortSteps))
    allocate(arrayDOYsplustwo(size(arrayDOYs) + 2))

    do i = 1,shortSteps       ! Creates the time steps in physics timesteps (in seconds)
      timesteps(i) = real(i - 1) * delt
    end do
    
    allocate(daylightIndYear(2,366,shortSteps),zenithAngYear(2,366,shortSteps), &
                    zenithNoon(2,366))

    latRad = latitude * pi / 180.00

    ! Assume we are going to run the model for at least one full year so just find the
    ! zenith angles and daylight timesteps for one year and store the values.
    ! First do the non-leap years
    do d = 1,365 
      zenithAngYear(1,d,:) = zenithAngles(timesteps,d,latRad,365,shortSteps)
      ! Find the zenith angle at noon
      zenithNoon(1,d) = zenithAngYear(1,d,midday)
      daylightIndYear(1,d,:) = daylightIndices(zenithAngYear(1,d,:),shortSteps)
    end do

     ! Now do the leap years (even if not running with leap, for simplicity)
    do d = 1,366 
      zenithAngYear(2,d,:) = zenithAngles(timesteps,d,latRad,366,shortSteps)
      ! Find the zenith angle at noon
      zenithNoon(2,d) = zenithAngYear(2,d,midday)
      daylightIndYear(2,d,:) = daylightIndices(zenithAngYear(2,d,:),shortSteps)
    end do

    if (leap) then
      call findLeapYears(actualMetStartYear-1,leapnow,arrayDOYsplustwo(1))  ! We start on the last day of the year before since we have the extra day added on the start
    else
      arrayDOYsplustwo(1) = 365
    end if 

    arrayDOYsplustwo(2:(ubound(arrayDOYsplustwo,1) - 1)) = arrayDOYs
    arrayDOYsplustwo(ubound(arrayDOYsplustwo,1)) = 365 !arbitrary, just need for padding for the padded day.

    d =  arrayDOYsplustwo(1)
    k = 1
    do i = 1,size(shortWave) / shortSteps      ! Once, every day
      start = (i - 1) * shortSteps + 1
      endpt = i * shortSteps

      swMean = sum(shortWave(start:endpt)) / numberMetInputinDay ! Finds the mean of this day's values

      if (arrayDOYsplustwo(k) == 365) then
        shortWave(start:endpt) = distributeDiurnally(zenithAngYear(1,d,:),daylightIndYear(1,d,:),zenithNoon(1,d),swMean,shortSteps)
      else !leap year
        shortWave(start:endpt) = distributeDiurnally(zenithAngYear(2,d,:),daylightIndYear(2,d,:),zenithNoon(2,d),swMean,shortSteps)
      end if 
      d = d + 1
     
      if (d > arrayDOYsplustwo(k)) then
        d = 1
        k = k + 1
      end if 
    end do

    deallocate(daylightIndYear,zenithAngYear,zenithNoon)
    deallocate(arrayDOYsplustwo, timesteps)

    end associate

  end subroutine diurnalDistribution
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_zenithAngles
  !! @{
  !> Find zenith angles depending on day of year and latitude
  function zenithAngles (timesteps, day, latRad, lastDOY, countr)

    implicit none

    integer, intent(in)          :: day
    real, intent(in)          :: timesteps(:)
    integer, intent(in)          :: countr
    integer, intent(in)          :: lastDOY
    real, intent(in)          :: latRad     !< In radians
    real, allocatable               :: zenithAngles(:)
    integer                         :: i
    real                            :: radHourAngle, degHourAngle, psi, dec

    real, parameter                 :: secondsInHour = 3600.
    real, parameter, dimension(4)   :: a = (/0.006918, - 0.399912, - 0.006758, - 0.002697/)
    real, parameter, dimension(4)   :: b = (/0.0,0.070257,0.000907,0.001480/)
    real, parameter, dimension(4)   :: n = (/0., 1., 2., 3./)

    allocate(zenithAngles(countr))

    psi = 2. * pi * real(day - 1) / real(lastDOY)
    dec = sum((a * cos(n * psi)) + (b * sin(n * psi)))

    ! Find the hour angle, convert it to radians then find the zenith angle(s).
    do i = 1,countr
      degHourAngle = 15. * (12. - (timesteps(i) / secondsInHour))
      radHourAngle = (degHourAngle / 360.) * 2. * pi
      zenithAngles(i) = acos((sin(latRad) * sin(dec)) + &
                        (cos(latRad) * cos(dec) * cos(radHourAngle)))
    end do

  end function zenithAngles
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_daylightIndices
  !! @{
  !> Find day lengths depending on zenith angles
  function daylightIndices (zenithAngles, countr)

    use classicParams, only : delt

    implicit none

    integer                         :: i, daylightCount
    integer, intent(in)             :: countr
    real, intent(in)                :: zenithAngles(:)
    integer, allocatable            :: daylightIndices(:)
    real                            :: zenithCos
    real                            :: dayLength

    allocate(daylightIndices(countr))
    daylightCount = 0
    do i = 1,countr
      zenithCos = cos(zenithAngles(i))
      if (zenithCos >= 0) then
        daylightCount = daylightCount + 1
        daylightIndices(i) = i
      else
        daylightIndices(i) = - 1
      end if
    end do
    ! dayLength = daylightCount * delt ! purely diagnostic.
    ! print*, 'daylength in seconds', dayLength

  end function daylightIndices
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_distributeDiurnally
  !! @{
  !> Determines correction for input values based on daylight indices and zenith angles
  function distributeDiurnally (zenithAngles, daylightIndices, zenithNoon, swMean, countr)

    implicit none

    integer, intent(in)          :: countr
    real, intent(in)          :: zenithAngles(:), zenithNoon, swMean
    integer, intent(in)          :: daylightIndices(:)
    real, allocatable         :: distributeDiurnally(:)
    real, allocatable         :: diurnalDistrib(:)
    integer                         :: i, daylightIndex
    real                            :: vsum, correction, diurnalMean

    allocate(diurnalDistrib(countr), distributeDiurnally(countr))

    vsum = 0.0
    do i = 1,countr
      daylightIndex = daylightIndices(i)              ! check with daylight_indices to see if it there is daylight at the time,
      if (daylightIndex > 0) then                     ! if there is find the value for s
        diurnalDistrib(i) = swMean * pi / 2. * cos((zenithAngles(daylightIndex) - zenithNoon) &
                            / (pi / 2. - zenithNoon) * pi / 2.)
      else ! else set it to 0
        diurnalDistrib(i) = 0
      end if
      vsum = vsum + diurnalDistrib(i)
    end do

    diurnalMean = vsum / countr

    if (diurnalMean > 0.) then
      correction = swMean / diurnalMean
    else
      correction = 0.
    end if
    distributeDiurnally = diurnalDistrib * correction

    deallocate(diurnalDistrib)

  end function distributeDiurnally
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_timeZone
  !! @{
  !> Find the local timezone relative to Greenwich.
  real function timeZone (longitude)

    use classicParams, only : delt

    implicit none

    real, intent(in)      :: longitude

    !> Each timezone is 15 deg of longitude per hour. So convert our physics
    !! timestep into a minutes equivalent.
    timeZone = real(nint(longitude / 15. * 60.)) / (delt / 60.)

    if (longitude >= 180. .or. longitude < 0) then ! The longitudes run from 0 to 360 or from -180 to 180
      timeZone = shortSteps - timezone
    else ! Because of how cshift works,this needs to be negative.
      timeZone = - timeZone
    end if

  end function timeZone
  !! @}

  !-----------------------------------------------------------------------------------------------------------------------------------------------------
  !> \ingroup metdisaggmodule_timeShift
  !! @{
  !> Perform a circular shift on the met arrays to account for the timezone the present cell is in.
  !! Also trims the met arrays to remove the two extra days added for the interpolations
  subroutine timeShift (timeZoneOffset, vcount, vcountPlus)

    use classicParams, only : c_switch

    implicit none

    real, intent(in)                :: timeZoneOffset
    integer, intent(in)             :: vcount
    integer, intent(in)             :: vcountPlus
    real, allocatable, dimension(:) :: tmpFss, tmpFdl, tmpPre, tmpTa, &
                                       tmpQa, tmpUv, tmpPres, tmpfracFsf, tmpFracSnow

    associate(allLocalTime => c_switch%allLocalTime)   !< Switch that determines if the timezone is shifted for the met data. Set in job options file.

    !> Do a circular shift to the arrays (except Fss!) to adjust for the timezone
    !! but only if you have the meteorology relative to Greenwich. Add time
    !! adjustment for Fss, when numberPhysInMet is 2 and linear interpolation
    !! is used for metFss.
    if (.not. allLocalTime) then 
      metFdl = cshift(metFdl,int(timeZoneOffset))
      metPre = cshift(metPre,int(timeZoneOffset))
      metTa = cshift(metTa,int(timeZoneOffset))
      metQa = cshift(metQa,int(timeZoneOffset))
      metUv = cshift(metUv,int(timeZoneOffset))
      metPres = cshift(metPres,int(timeZoneOffset))
      if (allocated(metfracFsf)) metfracFsf = cshift(metfracFsf,int(timeZoneOffset))
      if (allocated(metFracSnow)) metFracSnow = cshift(metFracSnow,int(timeZoneOffset))
      if (numberPhysInMet == 2) metFss = cshift(metFss,int(timeZoneOffset))
    end if 

    !> Transfer the present contents of the met*** arrays to temp ones.
    call move_alloc(metFss,tmpFss)
    call move_alloc(metFdl,tmpFdl)
    call move_alloc(metPre,tmpPre)
    call move_alloc(metTa,tmpTa)
    call move_alloc(metQa,tmpQa)
    call move_alloc(metUv,tmpUv)
    call move_alloc(metPres,tmpPres)
    
    allocate(metFss(vcount),metFdl(vcount),metPre(vcount),metTa(vcount), &
             metQa(vcount),metUv(vcount),metPres(vcount))

    ! Do this now for metfracFsf:
    if (allocated(metfracFsf)) then 
      call move_alloc(metfracFsf,tmpfracFsf)
      allocate(metfracFsf(vcount))
    end if
    ! Do this now for metfracSnow:
    if (allocated(metFracSnow)) then 
      call move_alloc(metFracSnow,tmpFracSnow)
      allocate(metFracSnow(vcount))
    end if
    metFss = tmpFss(shortSteps:vcountPlus - shortSteps)
    metFdl = tmpFdl(shortSteps:vcountPlus - shortSteps)
    metPre = tmpPre(shortSteps:vcountPlus - shortSteps)
    metTa = tmpTa(shortSteps:vcountPlus - shortSteps)
    metQa = tmpQa(shortSteps:vcountPlus - shortSteps)
    metUv = tmpUv(shortSteps:vcountPlus - shortSteps)
    metPres = tmpPres(shortSteps:vcountPlus - shortSteps)
    if (allocated(metfracFsf)) metfracFsf = tmpfracFsf(shortSteps:vcountPlus - shortSteps)
    if (allocated(metFracSnow)) metFracSnow = tmpFracSnow(shortSteps:vcountPlus - shortSteps)

    deallocate(tmpFss,tmpFdl,tmpPre,tmpTa,tmpQa,tmpUv,tmpPres)
    
    if (allocated(tmpfracFsf)) deallocate(tmpfracFsf)
    if (allocated(tmpFracSnow)) deallocate(tmpFracSnow)

    end associate
  end subroutine timeShift
  !! @}
  !-----------------------------------------------------------------------------------------------------------------------------------------------------
 !> \ingroup metdisaggmodule_setMetYearOrder
  !! @{
  !> Sets the setMetYearOrder, which is the order of the met years for the total run.
  !! This is determined by the c_switch%metOrder being set to random or sequential and 
  !! whether the run loops the meteorology or not. If metOrder is random, a Fisher-Yates shuffle
  !! of the met years that are going to be run through is performed.
  !! @author Joe Melton
  !!
  subroutine setMetYearOrder()

    use classicParams,  only : c_switch
    use modelStateDrivers, only : metYearOrder, runyrs

    implicit none

    integer :: metyrs
    integer, allocatable :: year_order(:)
    integer :: i, j, k, tmp
    real :: r

    ! Figure out how many years to run and whether that means cycling or not.

    ! Metloop is determined by comparing the total run years versus the number of years of met to use.
    ! the constraint is that this must be an integer
    metyrs = c_switch%actualMetEndYear - c_switch%actualMetStartYear + 1
    runyrs = c_switch%runEndYear - c_switch%runStartYear + 1
    if (metyrs /= 0) then
      ! Find metLoop. Round up in case the runyrs is not an integer multiple of metyrs
      c_switch%metLoop = ceiling(real(runyrs)/real(metyrs))
    else
      stop ('ERROR: Check your actualMetStartYear and actualMetEndYear!')
    end if 

    ! Now allocate the array that holds the year order
    allocate(metYearOrder(runyrs))

    ! Next we need to fill the entire array with met years. If the run
    ! is sequential, we do this and are done. If random, we do this and use it 
    ! as the starting point of the shuffle. Note that we don't require the 
    ! number of multiples (if cycling met) of actual met to be even, e.g. you
    ! can run 1901 - 1930 using met from 1901- 1920, if that floats your boat.
    j = 0
    do k = 1, runyrs ! run across all needed years
      if ((c_switch%actualMetStartYear + j) <= c_switch%actualMetEndYear) then
        j = j + 1
      else 
        j = 1
      end if 
      metYearOrder(k) = c_switch%actualMetStartYear + j -1
    end do 

    if (c_switch%metOrder == 'random') then

      allocate(year_order(runyrs))

      year_order = metYearOrder

      ! Perform Fisher-Yates shuffle
      do i = runyrs, 2, -1
        call random_number(r)       ! r in [0,1]
        j = int(r * i) + 1          ! j in [1,i]
        ! Swap year_order(i) and year_order(j)
        tmp = year_order(i)
        year_order(i) = year_order(j)
        year_order(j) = tmp
      end do
      
      ! Now that we have the order of the years for the entire run in random order, save them.
      metYearOrder = year_order
     
      deallocate(year_order)

    end if 

  end subroutine setMetYearOrder


  !! @}
  !-----------------------------------------------------------------------------------------------------------------------------------------------------


  !> \ingroup metdisaggmodule_setMetIndex
  !! @{
  !> Sets the metIndex, which is the position in the met files that is read in for each timestep.
  !! This is determined by the c_switch%metOrder being set to random. If so, a Fisher-Yates shuffle
  !! of the met years that are going to be run through is performed.
  !! @author Joe Melton
  !!
  subroutine setMetIndex(metYear, metTimeIndex)

    use classicParams,  only : c_switch, delt
    use modelStateDrivers, only : metYearOrder, metFss, metInputTimeStep

    implicit none

    integer, intent(out) :: metYear
    integer, intent(out) :: metTimeIndex

    integer :: nyears
    integer :: numberTimeStepsinDay
    integer, allocatable :: year_order(:)
    integer :: i, j, tmp, k
    real :: r
    integer :: lastDOY
    logical :: leapnow

    ! metOrder can only be sequential or random (checked for in readOptions)

    if (c_switch%metOrder == 'sequential') then
      metTimeIndex = 1    !< Counter used to move through the meteorological input arrays
      metYear = c_switch%actualMetStartYear
    else if (c_switch%metOrder == 'random') then

      ! Find the number of years
      nyears = size(metYearOrder)

      ! Also setMetIndex, which is determined by the year in the year order.
      ! First figure out how many timesteps are in the metFiles now
      
      metYear = metYearOrder(lbound(metYearOrder,dim=1))
      numberTimeStepsinDay = int(86400./delt)
      metTimeIndex = 1
      lastDOY=365
      if (c_switch%actualMetStartYear /= metYear) then 
        do i = c_switch%actualMetStartYear, metYear - 1
          if (c_switch%leap) call findLeapYears(i,leapnow,lastDOY)
          metTimeIndex = metTimeIndex + lastDOY * numberTimeStepsinDay
        end do
      end if 

    end if 

  end subroutine setMetIndex
  !! @}

  !> \ingroup metdisaggmodule_updateMetIndex
  !! @{
  !> Updates the metIndex, which is the position in the met files that is read in for each timestep.
  !! This is determined by the c_switch%metOrder being set to random. If so, a Fisher-Yates shuffle
  !! of the met years that are going to be run through is performed.
  !! @author Joe Melton
  !!
  subroutine updateMetIndex(IDAY, lastDOY, NCOUNT, NDAY, yrct, iyear, metTimeIndex)

    use classicParams,  only : c_switch,delt
    use modelStateDrivers, only : metYearOrder, metFss

    implicit none

    integer, intent(in) :: iday
    integer, intent(in) :: lastDOY
    integer, intent(in) :: NCOUNT
    integer, intent(in) :: NDAY
    integer, intent(in) :: yrct
    integer, intent(inout) :: iyear
    integer, intent(inout) :: metTimeIndex

    integer:: nyears
    integer :: timestepsPerYear
    integer :: numberTimeStepsinDay
    integer, allocatable :: year_order(:)
    integer :: i, j, tmp, idx
    integer :: lastDOYtmp
    real :: r
    logical :: leapnow

    ! metOrder can only be sequential or random (checked for in readOptions)

    if (c_switch%metOrder == 'sequential') then

      ! Check if we need to rewind and go from the first year again:
      if ((IDAY == lastDOY) .and. (NCOUNT == NDAY) .and. (iyear == c_switch%actualMetEndYear)) then
        metTimeIndex = 1
        iyear = 0  !set iyear back to 0 so updateMet knows it was rewound
      else 
        metTimeIndex = metTimeIndex + 1    !< increment counter used to move through the meteorological input arrays
                                           !! iyear is updated in updateMet so don't do that here.        
      end if 

    else if (c_switch%metOrder == 'random') then

      ! Determine if it should be simply incremented or do we need to switch to a different year
      if ((IDAY == lastDOY) .and. (NCOUNT == NDAY)) then

        numberTimeStepsinDay = int(86400./delt)
        metTimeIndex = 1
        lastDOYtmp=365
        if (c_switch%actualMetStartYear /= metYearOrder(yrct)) then
          do i = c_switch%actualMetStartYear, metYearOrder(yrct) - 1
            if (c_switch%leap) call findLeapYears(i,leapnow,lastDOYtmp)
            metTimeIndex = metTimeIndex + lastDOYtmp * numberTimeStepsinDay
            iyear = 0 ! reset iyear so it can be determined by updateMet.
          end do
        end if 

      else !! not the last day and timestep of a year so just increment metTimeIndex
           !! iyear is updated in updateMet so don't do that here.
        metTimeIndex = metTimeIndex + 1
      end if 

    end if 

  end subroutine updateMetIndex
  !! @}
  !> \namespace metdisaggmodule
  !> Performs disaggregation of input meteorological forcing arrays to the model
  !! physics timestep (commonly half-hour)

end module metDisaggModule
