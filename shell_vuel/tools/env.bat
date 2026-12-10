@echo off
call "C:\Program Files (x86)\Intel\oneAPI\compiler\latest\env\vars.bat" -arch intel64 vs2022
where ifort
ifort /QV
