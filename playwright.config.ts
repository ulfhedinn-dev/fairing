import { defineConfig } from "@playwright/test";

// Set CHROMIUM to use a browser that is already installed.
const executablePath = process.env.CHROMIUM;

// GitHub Pages serves the site from a folder, not from the root of its domain.
const url = "http://localhost:4173/fairing/";

export default defineConfig({
  testDir: "tests",
  timeout: 180_000,
  forbidOnly: !!process.env.CI,
  fullyParallel: true,
  workers: 2,
  reporter: process.env.CI ? "github" : "list",
  use: {
    baseURL: url,
    viewport: { width: 1280, height: 860 },
    launchOptions: executablePath ? { executablePath, args: ["--no-sandbox"] } : {},
  },
  webServer: {
    command: "npm run preview -- --base /fairing/ --port 4173 --strictPort",
    url,
    reuseExistingServer: !process.env.CI,
  },
});
