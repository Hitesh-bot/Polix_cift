document.addEventListener("DOMContentLoaded", function () {
    const toggleButton = document.getElementById("dark-mode-toggle");
    const darkModeIcon = document.getElementById("dark-mode-icon");
    const body = document.body;

    // Initialize dark mode functionality
    function initializeDarkMode() {
        // Check for Font Awesome icons (modern implementation)
        if (darkModeIcon && darkModeIcon.classList.contains('fas')) {
            // Font Awesome implementation
            if (localStorage.getItem("darkMode") === "enabled") {
                body.classList.add("dark-mode");
                darkModeIcon.classList.remove('fa-moon');
                darkModeIcon.classList.add('fa-sun');
            } else {
                darkModeIcon.classList.remove('fa-sun');
                darkModeIcon.classList.add('fa-moon');
            }
        } else if (darkModeIcon && darkModeIcon.src) {
            // SVG implementation
            const sunIcon = "/static/icons/sun.svg";
            const moonIcon = "/static/icons/moon.svg";
            
            if (localStorage.getItem("darkMode") === "enabled") {
                body.classList.add("dark-mode");
                darkModeIcon.src = sunIcon;
            } else {
                darkModeIcon.src = moonIcon;
            }
        }
    }

    // Toggle dark mode function
    function toggleDarkMode() {
        body.classList.toggle("dark-mode");

        if (body.classList.contains("dark-mode")) {
            localStorage.setItem("darkMode", "enabled");
            
            // Update icon based on type
            if (darkModeIcon && darkModeIcon.classList.contains('fas')) {
                // Font Awesome
                darkModeIcon.classList.remove('fa-moon');
                darkModeIcon.classList.add('fa-sun');
            } else if (darkModeIcon && darkModeIcon.src) {
                // SVG
                darkModeIcon.src = "/static/icons/sun.svg";
            }
        } else {
            localStorage.setItem("darkMode", "disabled");
            
            // Update icon based on type
            if (darkModeIcon && darkModeIcon.classList.contains('fas')) {
                // Font Awesome
                darkModeIcon.classList.remove('fa-sun');
                darkModeIcon.classList.add('fa-moon');
            } else if (darkModeIcon && darkModeIcon.src) {
                // SVG
                darkModeIcon.src = "/static/icons/moon.svg";
            }
        }
    }

    // Initialize dark mode on page load
    initializeDarkMode();

    // Add event listener for toggle button
    if (toggleButton) {
        toggleButton.addEventListener("click", toggleDarkMode);
    }

    // Additional utility functions that can be used across pages
    
    // Navbar scroll effect (if navbar exists)
    const navbar = document.querySelector('.navbar');
    if (navbar) {
        window.addEventListener('scroll', function() {
            if (window.scrollY > 50) {
                navbar.classList.add('scrolled');
            } else {
                navbar.classList.remove('scrolled');
            }
        });
    }

    // Initialize Bootstrap tooltips (if Bootstrap 5 is available)
    if (typeof bootstrap !== 'undefined') {
        const tooltipTriggerList = [].slice.call(document.querySelectorAll('[data-bs-toggle="tooltip"]'));
        const tooltipList = tooltipTriggerList.map(function(tooltipTriggerEl) {
            return new bootstrap.Tooltip(tooltipTriggerEl);
        });
    }
});
