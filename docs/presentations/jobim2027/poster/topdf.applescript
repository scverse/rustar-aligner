on run argv
  set inP to POSIX file (item 1 of argv)
  set outP to item 2 of argv
  tell application "Microsoft PowerPoint"
    open inP
    set d to active presentation
    save d in (POSIX file outP) as save as PDF
    close d saving no
  end tell
end run
