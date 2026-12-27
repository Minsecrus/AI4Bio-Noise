@echo off
setlocal
pushd "%~dp0.."
python -B -X utf8 -m link_audit demo --open
if errorlevel 1 pause
popd
endlocal
