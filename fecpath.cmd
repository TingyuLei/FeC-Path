@echo off
setlocal
set "HERE=%~dp0"
set "PYTHONPATH=%HERE%src;%PYTHONPATH%"
python -m fecpath.cli %*
exit /b %ERRORLEVEL%
