/*******************************************************************************
 * Copyright (C) 2017-2027 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/

package main

import (
	"archive/tar"
	"archive/zip"
	"bufio"
	"compress/gzip"
	"encoding/json"
	"fmt"
	"io"
	"log"
	"net/http"
	"os"
	"os/exec"
	"path"
	"path/filepath"
	"regexp"
	"runtime"
	"sort"
	"strconv"
	"strings"
	"time"
)

const URL = "https://github.com/TLCFEM/suanPan/releases"

var versionPattern = regexp.MustCompile(`suanPan-v(\d+)\.(\d+)(?:\.(\d+))?`)

type Asset struct {
	Name string `json:"name"`
}

type Release struct {
	TagName string  `json:"tag_name"`
	Assets  []Asset `json:"assets"`
}

func main() {
	if len(os.Args) >= 4 && os.Args[1] == "--apply" {
		if err := applyWithRetry(os.Args[2], os.Args[3]); err != nil {
			log.Printf("Error: %v", err)
			os.Exit(1)
		}
		return
	}

	shouldQuit, err := run()
	if err != nil {
		log.Printf("Error: %v", err)
	}
	if shouldQuit {
		os.Exit(1)
	}
}

func run() (bool, error) {
	fromMain := len(os.Args) > 1
	current := [3]int{}
	if fromMain {
		packed, err := strconv.Atoi(os.Args[1])
		if err != nil || packed < 0 {
			return false, fmt.Errorf("invalid version %q", os.Args[1])
		}
		current = [3]int{packed / 100, (packed / 10) % 10, packed % 10}
	}

	release, err := fetchLatestRelease()
	if err != nil {
		return false, err
	}
	latest, err := parseTagVersion(release.TagName)
	if err != nil {
		return false, err
	}
	if fromMain && !newer(latest, current) {
		return false, nil
	}

	fmt.Printf("Found new version %s, you can download it using this updater, or using package managers.\nDo you want to download now? [y/N] ", release.TagName)
	reader := bufio.NewReader(os.Stdin)
	if !readYes(reader) {
		return false, nil
	}

	var token string
	switch runtime.GOOS {
	case "windows":
		token = "win"
	case "linux":
		token = "linux"
	case "darwin":
		token = "macos"
	default:
		return false, nil
	}

	fmt.Printf("\nPlease note the following:\n")
	fmt.Printf("  `amd64` represents x86_64 Intel architecture.\n")
	fmt.Printf("  `arm64` represents ARM64/AAarch64 architecture.\n")
	fmt.Printf("  `mkl`/`aocl`/`openblas` select the linear algebra backend.\n")
	fmt.Printf("  `vtk` enables visualisation; `avx`/`no-avx` selects AVX2 support.\n")
	fmt.Printf("  `mpi` enables distributed parallelism.\n")
	fmt.Printf("  `ilp64` enables 64-bit integer indexing (default is 32-bit).\n")
	fmt.Printf("\nDownload the new version:\n")

	var packages []string
	for _, asset := range release.Assets {
		if strings.Contains(asset.Name, token) && isArchive(asset.Name) {
			packages = append(packages, asset.Name)
		}
	}
	sort.Strings(packages)
	for i, pkg := range packages {
		fmt.Printf("    [%d] %s\n", i, pkg)
	}
	if len(packages) == 0 {
		fmt.Printf("No suitable packages found for this platform.\n")
		return false, nil
	}

	fmt.Printf("\nPlease select the version you want to download (leave empty to exit): ")
	input, err := readLine(reader)
	if err != nil {
		return false, err
	}
	option, err := strconv.Atoi(strings.TrimSpace(input))
	if err != nil || option < 0 || option >= len(packages) {
		return false, nil
	}

	fileName := packages[option]
	fmt.Printf("Downloading files...\n")
	archivePath, err := downloadFile(URL+"/download/"+release.TagName+"/"+fileName, fileName)
	if err != nil {
		return false, err
	}
	fmt.Printf("Downloaded %s\n", archivePath)

	if !isSupportedArchive(archivePath) {
		fmt.Printf("Automatic self-update is not supported for this archive format.\nYou can manually extract the archive to overwrite the existing folder.\n")
		return false, nil
	}

	selfPath, err := os.Executable()
	if err != nil {
		return false, err
	}
	if resolved, err := filepath.EvalSymlinks(selfPath); err == nil {
		selfPath = resolved
	}
	destination := filepath.Dir(selfPath)
	if runtime.GOOS != "windows" {
		destination = filepath.Dir(destination)
	}

	fmt.Printf("The archive will be extracted into %s.\nDo you want to self-update now? [y/N] ", destination)
	if !readYes(reader) {
		fmt.Printf("You can manually extract the archive to overwrite the existing folder.\n")
		return false, nil
	}

	stageDir, err := os.MkdirTemp(destination, ".suanpan-update-")
	if err != nil {
		return false, err
	}
	if err := extractArchive(archivePath, stageDir); err != nil {
		os.RemoveAll(stageDir)
		return false, err
	}

	if runtime.GOOS == "windows" {
		if err := spawnApplyHelper(stageDir, destination); err != nil {
			return false, err
		}
		fmt.Printf("The update will complete after suanPan exits.\n")
		return true, nil
	}

	if err := applyStaged(stageDir, destination); err != nil {
		os.RemoveAll(stageDir)
		return false, err
	}
	fmt.Printf("Self-update completed.\n")
	return false, nil
}

func fetchLatestRelease() (Release, error) {
	client := &http.Client{Timeout: 10 * time.Second}
	request, err := http.NewRequest(http.MethodGet, "https://api.github.com/repos/TLCFEM/suanPan/releases/latest", nil)
	if err != nil {
		return Release{}, err
	}
	request.Header.Set("User-Agent", "suanPan-updater")
	response, err := client.Do(request)
	if err != nil {
		return Release{}, err
	}
	defer response.Body.Close()
	if response.StatusCode != http.StatusOK {
		return Release{}, fmt.Errorf("GitHub API returned %s", response.Status)
	}
	var release Release
	if err := json.NewDecoder(response.Body).Decode(&release); err != nil {
		return Release{}, err
	}
	if release.TagName == "" {
		return Release{}, fmt.Errorf("latest release has no tag name")
	}
	return release, nil
}

func parseTagVersion(tag string) ([3]int, error) {
	match := versionPattern.FindStringSubmatch(tag)
	if match == nil {
		return [3]int{}, fmt.Errorf("cannot parse version from tag %q", tag)
	}
	major, _ := strconv.Atoi(match[1])
	minor, _ := strconv.Atoi(match[2])
	patch := 0
	if match[3] != "" {
		patch, _ = strconv.Atoi(match[3])
	}
	return [3]int{major, minor, patch}, nil
}

func newer(a, b [3]int) bool {
	for i := range a {
		if a[i] != b[i] {
			return a[i] > b[i]
		}
	}
	return false
}

func readLine(reader *bufio.Reader) (string, error) {
	line, err := reader.ReadString('\n')
	if err != nil && err != io.EOF {
		return "", err
	}
	return line, nil
}

func readYes(reader *bufio.Reader) bool {
	line, err := readLine(reader)
	if err != nil {
		return false
	}
	input := strings.TrimSpace(line)
	return len(input) > 0 && (input[0] == 'y' || input[0] == 'Y')
}

func isArchive(name string) bool {
	lower := strings.ToLower(name)
	return strings.HasSuffix(lower, ".zip") || strings.HasSuffix(lower, ".tar.gz") || strings.HasSuffix(lower, ".tgz") || strings.HasSuffix(lower, ".7z")
}

func isSupportedArchive(name string) bool {
	lower := strings.ToLower(name)
	return strings.HasSuffix(lower, ".zip") || strings.HasSuffix(lower, ".tar.gz") || strings.HasSuffix(lower, ".tgz")
}

func downloadFile(link, fileName string) (string, error) {
	absolutePath, err := filepath.Abs(fileName)
	if err != nil {
		return "", err
	}
	client := &http.Client{Timeout: 15 * time.Minute}
	response, err := client.Get(link)
	if err != nil {
		return "", err
	}
	defer response.Body.Close()
	if response.StatusCode != http.StatusOK {
		return "", fmt.Errorf("download failed with %s", response.Status)
	}
	storage, err := os.Create(absolutePath)
	if err != nil {
		return "", err
	}
	_, copyErr := io.Copy(storage, response.Body)
	closeErr := storage.Close()
	if copyErr != nil {
		os.Remove(absolutePath)
		return "", copyErr
	}
	if closeErr != nil {
		os.Remove(absolutePath)
		return "", closeErr
	}
	return absolutePath, nil
}

func safePath(destination, name string) (string, string, error) {
	cleaned := path.Clean(strings.ReplaceAll(name, "\\", "/"))
	if cleaned == "." || cleaned == "" {
		return "", "", nil
	}
	if path.IsAbs(cleaned) || cleaned == ".." || strings.HasPrefix(cleaned, "../") || (len(cleaned) > 1 && cleaned[1] == ':') {
		return "", "", fmt.Errorf("unsafe path %q in archive", name)
	}
	target := filepath.Join(destination, filepath.FromSlash(cleaned))
	rel, err := filepath.Rel(destination, target)
	if err != nil || rel == ".." || strings.HasPrefix(rel, ".."+string(os.PathSeparator)) || filepath.IsAbs(rel) {
		return "", "", fmt.Errorf("unsafe path %q in archive", name)
	}
	return target, cleaned, nil
}

func validateSymlink(relative, link string) error {
	link = strings.ReplaceAll(link, "\\", "/")
	if path.IsAbs(link) || filepath.IsAbs(link) || (len(link) > 1 && link[1] == ':') {
		return fmt.Errorf("unsafe symlink %q -> %q", relative, link)
	}
	resolved := path.Clean(path.Join(path.Dir(relative), link))
	if resolved == ".." || strings.HasPrefix(resolved, "../") || path.IsAbs(resolved) {
		return fmt.Errorf("unsafe symlink %q -> %q", relative, link)
	}
	return nil
}

func extractArchive(archivePath, destination string) error {
	lower := strings.ToLower(archivePath)
	if strings.HasSuffix(lower, ".zip") {
		return extractZip(archivePath, destination)
	}
	if strings.HasSuffix(lower, ".tar.gz") || strings.HasSuffix(lower, ".tgz") {
		return extractTarGz(archivePath, destination)
	}
	return fmt.Errorf("unsupported archive format")
}

func extractTarGz(archivePath, destination string) error {
	file, err := os.Open(archivePath)
	if err != nil {
		return err
	}
	defer file.Close()
	gzipReader, err := gzip.NewReader(file)
	if err != nil {
		return err
	}
	defer gzipReader.Close()

	tarReader := tar.NewReader(gzipReader)
	for {
		header, err := tarReader.Next()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		target, relative, err := safePath(destination, header.Name)
		if err != nil {
			return err
		}
		if target == "" {
			continue
		}
		mode := header.FileInfo().Mode().Perm()
		if mode == 0 {
			mode = 0644
		}
		switch header.Typeflag {
		case tar.TypeDir:
			if err := os.MkdirAll(target, mode|0700); err != nil {
				return err
			}
		case tar.TypeReg, tar.TypeRegA:
			if err := os.MkdirAll(filepath.Dir(target), 0755); err != nil {
				return err
			}
			output, err := os.OpenFile(target, os.O_WRONLY|os.O_CREATE|os.O_TRUNC, mode)
			if err != nil {
				return err
			}
			_, copyErr := io.Copy(output, tarReader)
			closeErr := output.Close()
			if copyErr != nil {
				return copyErr
			}
			if closeErr != nil {
				return closeErr
			}
			if err := os.Chmod(target, mode); err != nil {
				return err
			}
		case tar.TypeSymlink:
			if err := validateSymlink(relative, header.Linkname); err != nil {
				return err
			}
			if err := os.MkdirAll(filepath.Dir(target), 0755); err != nil {
				return err
			}
			_ = os.Remove(target)
			if err := os.Symlink(header.Linkname, target); err != nil {
				return err
			}
		}
	}
}

func extractZip(archivePath, destination string) error {
	reader, err := zip.OpenReader(archivePath)
	if err != nil {
		return err
	}
	defer reader.Close()
	for _, file := range reader.File {
		target, _, err := safePath(destination, file.Name)
		if err != nil {
			return err
		}
		if target == "" {
			continue
		}
		if file.FileInfo().IsDir() || strings.HasSuffix(file.Name, "/") {
			if err := os.MkdirAll(target, 0755); err != nil {
				return err
			}
			continue
		}
		if err := os.MkdirAll(filepath.Dir(target), 0755); err != nil {
			return err
		}
		input, err := file.Open()
		if err != nil {
			return err
		}
		mode := file.Mode().Perm()
		if mode == 0 {
			mode = 0644
		}
		output, err := os.OpenFile(target, os.O_WRONLY|os.O_CREATE|os.O_TRUNC, mode)
		if err != nil {
			input.Close()
			return err
		}
		_, copyErr := io.Copy(output, input)
		closeOutErr := output.Close()
		closeInErr := input.Close()
		if copyErr != nil {
			return copyErr
		}
		if closeOutErr != nil {
			return closeOutErr
		}
		if closeInErr != nil {
			return closeInErr
		}
		if err := os.Chmod(target, mode); err != nil {
			return err
		}
	}
	return nil
}

func applyStaged(stageDir, destination string) error {
	var failures []string
	err := filepath.Walk(stageDir, func(current string, info os.FileInfo, walkErr error) error {
		if walkErr != nil {
			return walkErr
		}
		if current == stageDir {
			return nil
		}
		relative, err := filepath.Rel(stageDir, current)
		if err != nil {
			return err
		}
		target := filepath.Join(destination, relative)
		if info.IsDir() {
			return os.MkdirAll(target, 0755)
		}
		if err := os.MkdirAll(filepath.Dir(target), 0755); err != nil {
			failures = append(failures, err.Error())
			return nil
		}
		if err := os.Rename(current, target); err != nil {
			failures = append(failures, err.Error())
		}
		return nil
	})
	if err != nil {
		return err
	}
	if len(failures) > 0 {
		return fmt.Errorf("could not replace files: %s", strings.Join(failures, "; "))
	}
	os.RemoveAll(stageDir)
	return nil
}

func applyWithRetry(stageDir, destination string) error {
	var lastErr error
	for attempt := 0; attempt < 300; attempt++ {
		if lastErr = applyStaged(stageDir, destination); lastErr == nil {
			return nil
		}
		time.Sleep(100 * time.Millisecond)
	}
	return lastErr
}

func spawnApplyHelper(stageDir, destination string) error {
	selfPath, err := os.Executable()
	if err != nil {
		return err
	}
	source, err := os.Open(selfPath)
	if err != nil {
		return err
	}
	defer source.Close()

	pattern := "suanpan-updater-*"
	if runtime.GOOS == "windows" {
		pattern += ".exe"
	}
	temporary, err := os.CreateTemp("", pattern)
	if err != nil {
		return err
	}
	temporaryPath := temporary.Name()
	_, copyErr := io.Copy(temporary, source)
	closeErr := temporary.Close()
	if copyErr != nil || closeErr != nil {
		os.Remove(temporaryPath)
		if copyErr != nil {
			return copyErr
		}
		return closeErr
	}
	if err := os.Chmod(temporaryPath, 0755); err != nil {
		os.Remove(temporaryPath)
		return err
	}

	command := exec.Command(temporaryPath, "--apply", stageDir, destination)
	if err := command.Start(); err != nil {
		os.Remove(temporaryPath)
		return err
	}
	go func() {
		_ = command.Wait()
	}()
	return nil
}
