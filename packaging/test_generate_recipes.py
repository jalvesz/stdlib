#!/usr/bin/env python3
# SPDX-License-Identifier: MIT

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import generate_recipes
import release


class RecipeTests(unittest.TestCase):
    @patch.object(generate_recipes, "release_checksum", return_value="a" * 64)
    def test_both_recipes_use_same_release(self, checksum):
        with tempfile.TemporaryDirectory() as directory:
            paths = generate_recipes.generate("0.8.1", Path(directory))
            self.assertEqual(len(paths), 2)
            for path in paths:
                text = path.read_text(encoding="utf-8")
                self.assertIn("0.8.1", text)
                self.assertIn("a" * 64, text)
                self.assertNotIn("@VERSION@", text)
                self.assertNotIn("@SHA256@", text)
            checksum.assert_called_once_with("0.8.1")

    @patch.object(generate_recipes, "release_checksum", return_value="a" * 64)
    def test_existing_recipe_is_not_overwritten(self, checksum):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "spack/fortran-stdlib/package.py"
            path.parent.mkdir(parents=True)
            path.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                generate_recipes.generate("0.8.1", root)
            checksum.assert_not_called()
            self.assertEqual(path.read_text(encoding="utf-8"), "existing")
            self.assertFalse((root / "conda-forge/recipe/meta.yaml").exists())

    def test_invalid_version_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                generate_recipes.generate("v0.8.1", Path(directory))

    @patch.object(release, "validate_archive")
    @patch.object(release, "download_archive", return_value=(b"archive", "unused"))
    def test_checksum_uses_validated_archive(self, download, validate):
        self.assertEqual(
            release.release_checksum("0.8.1"),
            "0eb3e36bfb24dcd9bb1d1bece1531216b59539a8fde17ee80224af0653c92aa3",
        )
        download.assert_called_once_with("0.8.1")
        validate.assert_called_once_with(b"archive", "0.8.1")


if __name__ == "__main__":
    unittest.main()
