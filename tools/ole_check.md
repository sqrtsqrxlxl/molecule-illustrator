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
4. Register from your own command prompt or from a Bondpaper started from Explorer or Start. A registration made by a process that a packaged app started (for example a shell of Claude's desktop app) lands in that app's private copy of the registry, and Word and PowerPoint never see it (2026-12-18). Since round 16, Register for me (and Preferences ▸ Open/Save ▸ Register for Office) says so on the status line when Bondpaper runs with a package identity ("Registered, but Word and PowerPoint will not see it…"); started from Explorer it shows the normal "Registered Bondpaper Drawing…" line. Check both.
5. Restart Word and PowerPoint after registering: they read the Insert ▸ Object list once.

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

1. In a standalone Bondpaper window draw caffeine and press Ctrl+C. Expected status bar: "Copied (CDX, molfile, metafile, picture, embedded object)" (no CDXML since round 16; with Preferences ▸ Open/Save ▸ Copy CDXML as text on, "CDXML" is listed last).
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

## 10–14. Round-16 retests (window checks E1–E5)

Rebuild `target/release/bondpaper.exe` from the source that holds rounds 16 to 18 and register from your own command prompt (`bondpaper --register`), not from a shell started by another packaged app, then restart Word and PowerPoint. The check files are in `C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r18_check` (regenerated from the final round-18 source in verify-18; `index.txt` lists them). In the session these steps follow docs/dev/chemdraw_check.md's round-18 order (backlog 18 §5): 10 and 11 are its step 2 (right after the ChemDraw monomer-form files), and 12–14 with 6–8 are its step 6; 9 (unregister) is the user's call.

10. E4, plain paste. Copy caffeine in Bondpaper. In Word press Ctrl+V: expected a Bondpaper Drawing object, not a PNG picture. In PowerPoint press Ctrl+V: expected the object, not a text box of XML. Paste Special in both lists Bondpaper Drawing first, then Enhanced Metafile / Picture, and no Unicode text. Optional: turn on Preferences ▸ Open/Save ▸ Copy CDXML as text, copy, and paste into Notepad (CDXML text); Word's plain Ctrl+V should still insert the object. Turn it off again.
11. E1, labels. Draw `NC(=O)c1ccc(Cl)nc1` (O, Cl, N and NH2 labels) and insert it with Insert ▸ Object, File ▸ Update. In Word at 100 % zoom and in PowerPoint after enlarging the object by a corner handle, every label sits on its atom where the bonds meet it; no label is clipped at the top edge. Save the document and render `word/media/image1.emf` from the .docx (as in the round-15 session): same result. Paste Special ▸ Picture (Windows Metafile) gives the same placement. Also insert the three files `labels_object.emf` (the object picture), `labels_export.emf` (Export ▸ EMF) and `labels_export.wmf` (Export ▸ WMF) from `C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r18_check` with Insert ▸ Pictures: all three show the labels on their atoms.
12. E2, save refresh. Double-click the drawing, add a chlorine, do not choose Update, press Ctrl+S in Word. Expected: the picture in Word shows the chlorine right after the save (Word may then mark the document changed once more). Close Bondpaper and the document; reopen: data and picture both show the chlorine. Repeat with Word's close-with-Save instead of Ctrl+S.
13. E3, type name. Run `bondpaper --register` again (the AuxUserType\2 value changed to "Bondpaper Drawing"), restart Word, right-click a drawing: the menu reads "Bondpaper Drawing 对象" (Chinese UI) / "Bondpaper Drawing Object", never an empty name. Read-only check: `reg query "HKCU\Software\Classes\CLSID\{6B1D9F3E-4C2A-4E8B-9A57-2F0C3D8E5B71}\AuxUserType\2"` shows "Bondpaper Drawing".
14. E5, title. Save and close a document with a drawing, reopen it, double-click the drawing, and repeat twice more. Each time the window title reads "Drawing in <document> (Word)   —   Bondpaper" and the tab "Drawing in <document> (Word)", never "Untitled".

## Results table

Session 2026-12-18 (lead, Word 365 and PowerPoint, Chinese UI, round-15 build `target/preview.exe`): steps 1–5. The first registration (Register for me in a Bondpaper started from Claude's shell) was invisible to Office; the second, `--register` from the user's own PowerShell, worked after Word was restarted.

| Step | Word | PowerPoint | Notes |
|---|---|---|---|
| 1 Register | pass (second try) | pass | First try invisible to Office (packaged shell, see 1.4); `CoCreateInstance(LOCAL_SERVER)` 80040154 until `--register` from the user's shell |
| 2 Insert, Update, close | pass, faults E1, E3 | pass | Window "Drawing in 文档1 (Word)"; Update clears the "*"; title-bar X sends the edit. E1: labels shifted and clipped in the picture. E3: context menu `“”对象` |
| 3 Save, reopen, edit again | pass, faults E2, E5 | pass | Reopen shows the picture without bondpaper.exe; Ctrl+S while editing saves the newest data; closing with Save closes the tab. E2: the picture stays old after Ctrl+S or close-with-Save. E5: once "Untitled — Bondpaper" on reopen |
| 4 PowerPoint, resize | — | pass | Corner-handle resize scales the picture; double-click still opens caffeine |
| 5 Paste as embedded object | fail (E4) | fail (E4) | Word's Ctrl+V pasted a PNG, PowerPoint a text box of CDXML; Paste Special listed Bondpaper Drawing 对象, DIB, EMF, PNG (default) and Unicode text |
| 5.4 Paste Special picture | not recorded | not recorded | |
| 6 Two objects | not run | not run | |
| 7 Crash and detach | not run | not run | |
| 8 Stale registration | not run | not run | |
| 9 Unregister | not run | not run | The user's call |
| 10 Plain Ctrl+V gives the object (E4) | | | Round 16 |
| 11 Labels on their atoms (E1) | | | Round 16; also the three `r18_check` label pictures |
| 12 Ctrl+S / close refreshes the picture (E2) | | | Round 16 |
| 13 Context-menu type name (E3) | | | Round 16; re-register first |
| 14 Window title on reopen (E5) | | | Round 16 |
