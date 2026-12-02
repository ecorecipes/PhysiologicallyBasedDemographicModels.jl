"""
Weather forcing data for PBDM models.

Provides daily temperature (and optionally other variables) to drive
development rates, respiration, and photosynthesis.
"""

"""
    AbstractWeather

Supertype for weather/forcing data.
"""
abstract type AbstractWeather end

"""
    DailyWeather{T<:Real}

A single day of weather data.

# Fields
- `T_mean::T`: Mean daily temperature (°C)
- `T_min::T`: Minimum daily temperature (°C)
- `T_max::T`: Maximum daily temperature (°C)
- `radiation::T`: Solar radiation (MJ/m²/day)
- `photoperiod::T`: Day length (hours)
"""
struct DailyWeather{T <: Real}
    T_mean::T
    T_min::T
    T_max::T
    radiation::T
    photoperiod::T
end

function DailyWeather(
        T_mean::Real, T_min::Real, T_max::Real;
        radiation::Real = 0.0, photoperiod::Real = 12.0
    )
    T = promote_type(
        typeof(T_mean), typeof(T_min), typeof(T_max),
        typeof(radiation), typeof(photoperiod)
    )
    return DailyWeather(T(T_mean), T(T_min), T(T_max), T(radiation), T(photoperiod))
end

# Convenience: mean temp only
function DailyWeather(T_mean::Real)
    return DailyWeather(T_mean, T_mean, T_mean)
end

"""
    WeatherSeries{T<:Real}

Time series of daily weather data indexed by calendar day.

# Fields
- `days::Vector{DailyWeather{T}}`: Weather data for each day
- `day_offset::Int`: Calendar day corresponding to index 1
"""
struct WeatherSeries{T <: Real} <: AbstractWeather
    days::Vector{DailyWeather{T}}
    day_offset::Int
end

function WeatherSeries(days::Vector{DailyWeather{T}}; day_offset::Int = 1) where {T}
    return WeatherSeries{T}(days, day_offset)
end

"""Construct WeatherSeries from a vector of mean temperatures."""
function WeatherSeries(temps::AbstractVector{<:Real}; day_offset::Int = 1)
    days = [DailyWeather(t) for t in temps]
    return WeatherSeries(days; day_offset = day_offset)
end

"""Get weather for calendar day `d`."""
function get_weather(ws::WeatherSeries, d::Int)
    idx = d - ws.day_offset + 1
    1 <= idx <= length(ws.days) || error("Day $d out of weather data range")
    return ws.days[idx]
end

Base.length(ws::WeatherSeries) = length(ws.days)

"""
    SinusoidalWeather{T<:Real} <: AbstractWeather

Generate synthetic daily weather from sinusoidal annual temperature.
Useful for testing.

`T(d) = T_mean + amplitude * sin(2π(d - phase) / 365)`
"""
struct SinusoidalWeather{T <: Real} <: AbstractWeather
    T_mean::T
    amplitude::T
    phase::T       # day of year for peak temperature
    radiation::T   # constant daily radiation

    function SinusoidalWeather(T_mean::T, amplitude::T, phase::T, radiation::T) where {T <: Real}
        return new{T}(T_mean, amplitude, phase, radiation)
    end
end

function SinusoidalWeather(
        T_mean::Real, amplitude::Real;
        phase::Real = 200.0, radiation::Real = 20.0
    )
    T = promote_type(typeof(T_mean), typeof(amplitude), typeof(phase), typeof(radiation))
    return SinusoidalWeather(T(T_mean), T(amplitude), T(phase), T(radiation))
end

function get_weather(sw::SinusoidalWeather, d::Int)
    temp = sw.T_mean + sw.amplitude * sin(2π * (d - sw.phase) / 365)
    return DailyWeather(
        temp, temp - 3, temp + 3;
        radiation = sw.radiation, photoperiod = 12.0
    )
end
