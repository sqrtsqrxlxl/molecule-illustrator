# Office embedding check (manual protocol, R7-5)

The unit tests in `src/tests_r7_5.rs` drive the Bondpaper Drawing server the way a container does, including through cross-process marshalling, but they never register the class or start Office. This protocol is the end-to-end check, run by a person on a Windows machine with Microsoft Word and PowerPoint. It changes only the current user's registry, and step 9 undoes that.

Record for each numbered step: pass or fail, the Office version, and a note or screenshot for any failure.

## 0. Prepare

1. Build: `.\build.ps1` (or `cargo build --release`). Use the executable at a stable path, for example `C:\Tools\Bondpaper\bondpaper.exe`; the registration records that path.
2. Close every running Bondpaper window.
3. Note what the clipboard and Word show before registration: copy a structure in Bondpaper and paste it into Word. Expected: a picture (no "Bondpaper Drawing" object). Undo the paste.

## 1. Register

1. Run `C:\Tools\Bondpaper\bondpaper.exe --register`. Expected: a message "Registered Bondpaper Drawing for this user (…)".
2. Start Bondpaper normally and open File ▸ Preferences ▸ Open/Save. Expected: "Registered for this user: Insert ▸ Object lists Bondpaper Drawing." Close Bondpaper.
3. Optional, read-only check in a command prompt:
   ```
   reg query "HKCU\Software\Classes\CLSID\{6B1D9F3E-4C2A-4E8B-9A57-2F0C3D8E5B71}" /s
   reg query "HKCU\Software\Classes\Bondpaper.Drawing.1" /s
   ```
   Expected: LocalServer32 is the quoted executable path, InprocHandler32 is ole32.dll, there are Insertable, Verb\0 (&Edit,0,2), Verb\1 (&Open,0,2) and DataFormats entries.

## 2. Word: insert a new object

1. Open Word with a new blank document.
2. Insert ▸ Object ▸ Object… ▸ Create New ▸ Bondpaper Drawing ▸ OK. Expected: a Bondpaper window opens with one empty tab titled "Drawing in Document1 (Word)" (or similar); Word shows a hatched placeholder.
3. Draw a structure, for example aspirin. Choose File ▸ Update Word. Expected: the picture in Word changes to the drawing at once; the Bondpaper tab title loses its "*".
4. Add a chlorine somewhere, then close the Bondpaper window (title-bar X). Expected: no "save changes?" question; the window closes; the Word picture shows the chlorine; the hatching disappears.
5. Compare: the picture in Word has the same atoms, bonds, labels and colours as the drawing, with no clipped text. Right-click the picture: the menu has "Bondpaper Drawing Object" with Edit and Open.

## 3. Word: save, reopen, edit again

1. Save the document as `ole_check.docx` and close Word completely.
2. Reopen `ole_check.docx`. Expected: the drawing shows without starting Bondpaper (check Task Manager: no bondpaper.exe).
3. Double-click the drawing. Expected: Bondpaper opens the same drawing (aspirin with the chlorine) in a tab.
4. Change a bond, then File ▸ Close and Return to Word. Expected: the window closes and Word shows the change.
5. Double-click again, change something, and while the Bondpaper window is still open press Ctrl+S in Word. Expected: Word saves without a prompt. Close Bondpaper, close Word without saving again, reopen: the change made before Ctrl+S is there.
6. Double-click again, make a change, then close the Word document (choose Save when Word asks). Expected: the Bondpaper tab closes by itself; reopening shows the change.

## 4. PowerPoint

Repeat sections 2 and 3 in PowerPoint (Insert ▸ Object ▸ Bondpaper Drawing; save as `ole_check.pptx`; reopen; double-click; Update; Close and Return). Also check that resizing the object on the slide by its corner handle scales the picture and that double-clicking afterwards still opens the same drawing.

## 5. Copy and paste as an embedded object

1. In a standalone Bondpaper window draw caffeine and press Ctrl+C. Expected status bar: "Copied (CDXML, CDX, molfile, metafile, picture, embedded object)".
2. In Word press Ctrl+V. Expected: a Bondpaper Drawing object (right-click shows "Bondpaper Drawing Object"), not a plain picture, showing caffeine. Bondpaper does not need to be running for the picture to appear.
3. Double-click it. Expected: Bondpaper opens caffeine for editing; Update works as in section 2.
4. Copy again in Bondpaper and use Word's Paste Special. Expected: the list offers Bondpaper Drawing (object) and picture formats such as Picture (Enhanced Metafile) and Bitmap; choosing the metafile pastes a picture. Copying that picture back into Bondpaper still restores caffeine (CDX in the metafile).
5. Exit Bondpaper and paste in Word again. Expected: the embedded object still pastes (the clipboard was flushed).
6. Repeat 2–3 in PowerPoint.

## 6. Two objects

Insert two Bondpaper drawings in one Word document and double-click both. Expected: two Bondpaper windows (one per object); updating one changes only its own picture.

## 7. Crash and detach

1. Double-click a drawing, edit it, and end WINWORD.EXE in Task Manager. Expected: the Bondpaper tab stays open with the edits, its status line says the other program let go of the drawing, and closing it asks whether to save.

## 8. Stale registration

1. Copy `bondpaper.exe` to another folder and start the copy. Preferences ▸ Open/Save says the registration belongs to another copy and offers "Register for Office". Do not click it unless you mean to switch copies.

## 9. Unregister

1. Run `bondpaper.exe --unregister`. Expected: "Removed the Bondpaper Drawing registration for this user".
2. Insert ▸ Object no longer lists Bondpaper Drawing. Existing documents still show their pictures; double-clicking a drawing reports that the program cannot be found (Office's message).
3. Copy in Bondpaper and paste into Word: a picture again (no embedded object).
4. Optional read-only check: the `reg query` commands of step 1.3 report that the keys do not exist.

## Results table

| Step | Word | PowerPoint | Notes |
|---|---|---|---|
| 2 Insert, Update, close | | | |
| 3 Save, reopen, edit again | | | |
| 5 Paste as embedded object | | | |
| 5.4 Paste Special picture | | | |
| 6 Two objects | | | |
| 7 Crash and detach | | | |
| 9 Unregister | | | |
